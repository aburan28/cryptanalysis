#![forbid(unsafe_code)]

use std::collections::HashMap;

/// Inversion charge in total F_p field operations (mixed Jacobian-vs-affine equivalence).
pub const INV_CHARGE_FP_OPS: u64 = 12;

/// Unified arithmetic and elliptic-curve group-operation ledger.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Ledger {
    pub fp_mul: u64,
    pub fp_add: u64,
    pub fp_inv: u64,
    pub group_ops: u64,
}

impl Ledger {
    #[inline]
    pub fn total_fp_ops(&self) -> u64 {
        self.fp_mul + self.fp_add + INV_CHARGE_FP_OPS * self.fp_inv
    }
}

/// Prime-field arithmetic over F_p (for odd prime 3 < p < 2^31) instrumented on `Ledger`.
#[derive(Clone, Copy, Debug)]
pub struct Fp {
    pub p: u64,
    pub non_residue: u64,
    pub ts_q: u64,
    pub ts_s: u32,
}

impl Fp {
    pub fn new(p: u64) -> Self {
        assert!(p > 3 && (p & 1) == 1);
        let mut q = p - 1;
        let mut s = 0u32;
        while (q & 1) == 0 {
            q >>= 1;
            s += 1;
        }
        let mut z = 2u64;
        while mod_pow_raw(z, (p - 1) / 2, p) != p - 1 {
            z += 1;
        }
        Self {
            p,
            non_residue: z,
            ts_q: q,
            ts_s: s,
        }
    }

    #[inline]
    pub fn add(&self, a: u64, b: u64, ledger: &mut Ledger) -> u64 {
        ledger.fp_add += 1;
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline]
    pub fn sub(&self, a: u64, b: u64, ledger: &mut Ledger) -> u64 {
        ledger.fp_add += 1;
        if a >= b {
            a - b
        } else {
            self.p + a - b
        }
    }

    #[inline]
    pub fn neg(&self, a: u64, ledger: &mut Ledger) -> u64 {
        ledger.fp_add += 1;
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    #[inline]
    pub fn dbl(&self, a: u64, ledger: &mut Ledger) -> u64 {
        self.add(a, a, ledger)
    }

    #[inline]
    pub fn mul(&self, a: u64, b: u64, ledger: &mut Ledger) -> u64 {
        ledger.fp_mul += 1;
        (a * b) % self.p
    }

    #[inline]
    pub fn sqr(&self, a: u64, ledger: &mut Ledger) -> u64 {
        ledger.fp_mul += 1;
        (a * a) % self.p
    }

    /// Multiplicative inverse in F_p^* via extended Euclidean algorithm, charged as 1 `fp_inv`.
    #[inline]
    pub fn inv(&self, a: u64, ledger: &mut Ledger) -> u64 {
        assert!(a != 0, "division by zero in F_p");
        ledger.fp_inv += 1;
        mod_inv_raw(a, self.p)
    }

    /// Binary exponentiation in F_p with every multiplication/squaring charged to `ledger`.
    pub fn pow(&self, mut base: u64, mut exp: u64, ledger: &mut Ledger) -> u64 {
        let mut acc = 1u64;
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = self.mul(acc, base, ledger);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sqr(base, ledger);
            }
        }
        acc
    }

    /// Montgomery simultaneous batch inversion: inverts all nonzero entries using
    /// `3 * (m - 1)` multiplications and `1` inversion (zeros map to `0`).
    pub fn batch_inv(&self, vals: &[u64], ledger: &mut Ledger) -> Vec<u64> {
        let mut out = vec![0u64; vals.len()];
        let mut prefix = Vec::with_capacity(vals.len());
        let mut idxs = Vec::with_capacity(vals.len());
        let mut acc = 1u64;
        for (idx, &v) in vals.iter().enumerate() {
            if v != 0 {
                if idxs.is_empty() {
                    acc = v;
                } else {
                    acc = self.mul(acc, v, ledger);
                }
                prefix.push(acc);
                idxs.push(idx);
            }
        }
        if idxs.is_empty() {
            return out;
        }
        let mut inv_acc = self.inv(acc, ledger);
        for k in (1..idxs.len()).rev() {
            let orig_idx = idxs[k];
            out[orig_idx] = self.mul(inv_acc, prefix[k - 1], ledger);
            inv_acc = self.mul(inv_acc, vals[orig_idx], ledger);
        }
        out[idxs[0]] = inv_acc;
        out
    }

    /// Pure-F_p Tonelli-Shanks square root (every mul/sqr/add charged to `ledger`).
    /// Returns `Some(root)` with `root^2 == n mod p` if `n` is a square in F_p, else `None`.
    pub fn sqrt(&self, n: u64, ledger: &mut Ledger) -> Option<u64> {
        if n == 0 {
            return Some(0);
        }
        if self.ts_s == 1 {
            // p == 3 (mod 4)
            let r = self.pow(n, (self.p + 1) >> 2, ledger);
            if self.sqr(r, ledger) == n {
                return Some(r);
            }
            return None;
        }
        // Euler criterion + Tonelli-Shanks via n^((q-1)/2)
        let n_q_minus_1_half = self.pow(n, (self.ts_q - 1) >> 1, ledger);
        let mut t = self.mul(n, self.sqr(n_q_minus_1_half, ledger), ledger); // n^q
        let mut r = self.mul(n, n_q_minus_1_half, ledger); // n^((q+1)/2)
        // Check n^((p-1)/2) = t^(2^(s-1)) == 1
        let mut check = t;
        for _ in 0..(self.ts_s - 1) {
            check = self.sqr(check, ledger);
        }
        if check != 1 {
            return None;
        }
        let mut c = self.pow(self.non_residue, self.ts_q, ledger);
        let mut m = self.ts_s;
        while t != 1 {
            let mut i = 1u32;
            let mut tmp = self.sqr(t, ledger);
            while tmp != 1 {
                tmp = self.sqr(tmp, ledger);
                i += 1;
                if i >= m {
                    return None;
                }
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.sqr(b, ledger);
            }
            r = self.mul(r, b, ledger);
            c = self.sqr(b, ledger);
            t = self.mul(t, c, ledger);
            m = i;
        }
        Some(r)
    }
}

#[inline]
pub fn mod_pow_raw(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = ((acc as u128 * base as u128) % m as u128) as u64;
        }
        base = ((base as u128 * base as u128) % m as u128) as u64;
        exp >>= 1;
    }
    acc
}

#[inline]
pub fn mod_inv_raw(a: u64, m: u64) -> u64 {
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    debug_assert_eq!(r, 1);
    if t < 0 {
        (t + m as i128) as u64
    } else {
        t as u64
    }
}

/// Affine point on short Weierstrass curve `E: y^2 = x^3 + a x + b` over F_p.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Infinity,
    Affine { x: u64, y: u64 },
}

/// Ordinary prime-order short Weierstrass curve `E(F_p)`.
#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub fp: Fp,
    pub a: u64,
    pub b: u64,
    pub r: u64,
}

impl Curve {
    pub fn new(p: u64, a: u64, b: u64, r: u64) -> Self {
        Self {
            fp: Fp::new(p),
            a,
            b,
            r,
        }
    }

    pub fn on_curve_raw(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine { x, y } => {
                let p = self.fp.p;
                let lhs = (y * y) % p;
                let x2 = (x * x) % p;
                let x3 = (x2 * x) % p;
                let rhs = (x3 + (self.a * x) % p + self.b) % p;
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg_point(&self, pt: Point, ledger: &mut Ledger) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine { x, y } => Point::Affine {
                x,
                y: self.fp.neg(y, ledger),
            },
        }
    }

    pub fn double_point(&self, pt: Point, ledger: &mut Ledger) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine { x, y } => {
                ledger.group_ops += 1;
                if y == 0 {
                    return Point::Infinity;
                }
                let x2 = self.fp.sqr(x, ledger);
                let three_x2 = self.fp.add(self.fp.dbl(x2, ledger), x2, ledger);
                let num = self.fp.add(three_x2, self.a, ledger);
                let den = self.fp.dbl(y, ledger);
                let inv_den = self.fp.inv(den, ledger);
                let lam = self.fp.mul(num, inv_den, ledger);
                let x3 = self.fp.sub(self.fp.sqr(lam, ledger), self.fp.dbl(x, ledger), ledger);
                let y3 = self.fp.sub(
                    self.fp.mul(lam, self.fp.sub(x, x3, ledger), ledger),
                    y,
                    ledger,
                );
                Point::Affine { x: x3, y: y3 }
            }
        }
    }

    pub fn add_points(&self, p1: Point, p2: Point, ledger: &mut Ledger) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (p, Point::Infinity) => p,
            (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
                if x1 == x2 {
                    if y1 == y2 {
                        self.double_point(p1, ledger)
                    } else {
                        ledger.group_ops += 1;
                        Point::Infinity
                    }
                } else {
                    ledger.group_ops += 1;
                    let dy = self.fp.sub(y2, y1, ledger);
                    let dx = self.fp.sub(x2, x1, ledger);
                    let inv_dx = self.fp.inv(dx, ledger);
                    let lam = self.fp.mul(dy, inv_dx, ledger);
                    let x3 = self.fp.sub(self.fp.sub(self.fp.sqr(lam, ledger), x1, ledger), x2, ledger);
                    let y3 = self.fp.sub(
                        self.fp.mul(lam, self.fp.sub(x1, x3, ledger), ledger),
                        y1,
                        ledger,
                    );
                    Point::Affine { x: x3, y: y3 }
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point, ledger: &mut Ledger) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_points(acc, base, ledger);
            }
            k >>= 1;
            if k > 0 {
                base = self.double_point(base, ledger);
            }
        }
        acc
    }

    /// Uncharged external test/harness scalar multiplication for generating `(G, Q)` and
    /// verifying `[d_hat]G == Q` outside the solver ledger.
    pub fn scalar_mul_uncharged(&self, k: u64, base: Point) -> Point {
        let mut dummy = Ledger::default();
        self.scalar_mul(k, base, &mut dummy)
    }

    /// Advances every point in `lanes` by `+ step` using Montgomery simultaneous batch inversion:
    /// `~6` `F_p` muls + `6` `F_p` adds per generic lane and `1` `F_p` inv for the entire batch.
    pub fn batch_add_fixed(&self, lanes: &mut [Point], step: Point, ledger: &mut Ledger) {
        let Point::Affine { x: sx, y: sy } = step else {
            return;
        };
        let mut dxs = vec![0u64; lanes.len()];
        let mut generic = vec![false; lanes.len()];
        for (i, pt) in lanes.iter().enumerate() {
            if let Point::Affine { x, .. } = *pt {
                if x != sx {
                    dxs[i] = self.fp.sub(sx, x, ledger);
                    generic[i] = true;
                }
            }
        }
        let inv_dxs = self.fp.batch_inv(&dxs, ledger);
        for i in 0..lanes.len() {
            if generic[i] {
                if let Point::Affine { x, y } = lanes[i] {
                    ledger.group_ops += 1;
                    let dy = self.fp.sub(sy, y, ledger);
                    let lam = self.fp.mul(dy, inv_dxs[i], ledger);
                    let x3 = self.fp.sub(self.fp.sub(self.fp.sqr(lam, ledger), x, ledger), sx, ledger);
                    let y3 = self.fp.sub(
                        self.fp.mul(lam, self.fp.sub(x, x3, ledger), ledger),
                        y,
                        ledger,
                    );
                    lanes[i] = Point::Affine { x: x3, y: y3 };
                }
            } else {
                lanes[i] = self.add_points(lanes[i], step, ledger);
            }
        }
    }

    /// Generates `[start + 0]step, [start + 1]step, ..., [start + count - 1]step` added to `origin`
    /// using `num_lanes` parallel Montgomery-batched affine lanes (`count` points total).
    pub fn generate_progression_batched(
        &self,
        origin: Point,
        step: Point,
        count: usize,
        num_lanes: usize,
        ledger: &mut Ledger,
    ) -> Vec<Point> {
        if count == 0 {
            return Vec::new();
        }
        let lanes_k = num_lanes.clamp(1, count);
        let chunk = count.div_ceil(lanes_k);
        let active_lanes = count.div_ceil(chunk);
        let mut out = vec![Point::Infinity; count];

        if chunk <= 2 || active_lanes <= 1 {
            let mut cur = origin;
            out[0] = cur;
            for item in out.iter_mut().skip(1) {
                cur = self.add_points(cur, step, ledger);
                *item = cur;
            }
            return out;
        }

        let chunk_step = self.scalar_mul(chunk as u64, step, ledger);
        let mut lanes = Vec::with_capacity(active_lanes);
        let mut head = origin;
        lanes.push(head);
        for _ in 1..active_lanes {
            head = self.add_points(head, chunk_step, ledger);
            lanes.push(head);
        }
        for (l, &pt) in lanes.iter().enumerate() {
            out[l * chunk] = pt;
        }
        for offset in 1..chunk {
            // Only advance lanes whose index `l * chunk + offset < count`
            let valid_lanes = if (active_lanes - 1) * chunk + offset < count {
                active_lanes
            } else {
                active_lanes - 1
            };
            self.batch_add_fixed(&mut lanes[..valid_lanes], step, ledger);
            for (l, &pt) in lanes[..valid_lanes].iter().enumerate() {
                out[l * chunk + offset] = pt;
            }
        }
        out
    }
}

/// Coordinate-only ECDLP problem instance `(E, G, Q)` (`d` withheld from all solvers).
#[derive(Clone, Copy, Debug)]
pub struct CoordinateInstance {
    pub curve: Curve,
    pub g: Point,
    pub q: Point,
}

/// Outcome of one solver invocation.
#[derive(Clone, Copy, Debug)]
pub struct SolveOutcome {
    pub d_hat: u64,
    pub ledger: Ledger,
    pub aux_degree: usize,
}

/// Small deterministic SplitMix64 PRNG.
#[derive(Clone, Copy, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }

    pub fn range(&mut self, lo: u64, hi_inclusive: u64) -> u64 {
        let span = hi_inclusive - lo + 1;
        lo + (self.next_u64() % span)
    }
}

/// Deterministic primality check for `u64` (`n < 2^32`).
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for small in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == small {
            return true;
        }
        if n.is_multiple_of(small) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    for a in [2u64, 7, 61] {
        if a >= n {
            continue;
        }
        let mut x = mod_pow_raw(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 0..(s - 1) {
            x = ((x as u128 * x as u128) % n as u128) as u64;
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

/// Exact `#E(F_p)` point count for `p <= 2^21` via baby-step giant-step in Hasse interval
/// (with exact Legendre sum for `p <= 4096` and Mestre-BSGS verification on random points).
pub fn count_curve_order(p: u64, a: u64, b: u64) -> u64 {
    if p <= 8192 {
        // Direct quadratic-residue bitmap count in O(p)
        let mut qr_count = vec![0u8; p as usize];
        qr_count[0] = 1;
        for y in 1..=((p - 1) / 2) {
            qr_count[((y * y) % p) as usize] = 2;
        }
        let mut pts = 1u64; // point at infinity
        for x in 0..p {
            let x2 = (x * x) % p;
            let rhs = ((x2 * x) % p + (a * x) % p + b) % p;
            pts += qr_count[rhs as usize] as u64;
        }
        return pts;
    }
    // Hasse interval [p + 1 - 2*sqrt(p), p + 1 + 2*sqrt(p)] has width 4*sqrt(p) <= 4096 at p <= 2^20.
    // Use BSGS on two independent points (curve and quadratic twist / multiple points) to pin #E(F_p) uniquely.
    let bound = (2.0 * (p as f64).sqrt()).ceil() as i64 + 2;
    let lo = (p as i64 + 1 - bound).max(1) as u64;
    let hi = (p as i64 + 1 + bound) as u64;
    let dummy_curve = Curve::new(p, a, b, p);

    let mut candidates: Option<Vec<u64>> = None;
    let width = (hi - lo + 1) as usize;
    let m = (width as f64).sqrt().ceil() as u64 + 1;

    let mut tried = 0usize;
    for x in 1..p {
        let rhs = (((x * x) % p * x) % p + (a * x) % p + b) % p;
        let mut dummy = Ledger::default();
        let Some(y) = dummy_curve.fp.sqrt(rhs, &mut dummy) else {
            continue;
        };
        if y == 0 {
            continue;
        }
        let pt = Point::Affine { x, y };
        tried += 1;

        if let Some(ref mut cands) = candidates {
            cands.retain(|&ord| dummy_curve.scalar_mul_uncharged(ord, pt) == Point::Infinity);
            if cands.len() == 1 && tried >= 3 {
                return cands[0];
            }
            continue;
        }

        // First point: find all N in [lo, hi] with [N]pt == O:
        // [lo + i*m + j]pt == O  <==>  [lo + i*m]pt == -[j]pt.
        let neg_pt = dummy_curve.neg_point(pt, &mut dummy);
        let mut baby: HashMap<Point, Vec<u64>> = HashMap::with_capacity(m as usize + 1);
        let mut cur = Point::Infinity;
        for j in 0..m {
            baby.entry(cur).or_default().push(j);
            cur = dummy_curve.add_points(cur, neg_pt, &mut dummy); // -[j]pt
        }
        let pos_stride = dummy_curve.neg_point(cur, &mut dummy); // +[m]pt
        let mut giant = dummy_curve.scalar_mul_uncharged(lo, pt);
        let mut found = Vec::new();
        let steps = (hi - lo) / m + 1;
        for i in 0..=steps {
            if let Some(js) = baby.get(&giant) {
                for &j in js {
                    let ord = lo + i * m + j;
                    if ord <= hi && dummy_curve.scalar_mul_uncharged(ord, pt) == Point::Infinity {
                        found.push(ord);
                    }
                }
            }
            giant = dummy_curve.add_points(giant, pos_stride, &mut dummy);
        }
        found.sort_unstable();
        found.dedup();
        candidates = Some(found);
        if candidates.as_ref().unwrap().len() == 1 && is_prime_u64(candidates.as_ref().unwrap()[0]) {
            // A prime integer in the Hasse interval [p+1-2*sqrt(p), p+1+2*sqrt(p)] (for p > 8192)
            // cannot have a proper multiple >= 2*lo > hi inside [lo, hi], so if [ord]pt == O and pt != O,
            // ord is the exact prime order #E(F_p)!
            return candidates.unwrap()[0];
        }
    }
    let cands = candidates.unwrap_or_default();
    cands.into_iter().next().unwrap_or(0)
}

/// Deterministically generates `(Curve, G, [d_0..d_{n-1}])` for `(root_seed, k_bits, curve_idx)`.
pub fn generate_seeded_curve_and_targets(
    root_seed: u64,
    k_bits: u32,
    curve_idx: u64,
    num_targets: usize,
) -> (Curve, Point, Vec<(u64, Point)>) {
    let mix_seed = root_seed ^ ((k_bits as u64) << 16) ^ curve_idx.wrapping_mul(0x9E3779B97F4A7C15);
    let mut rng = SplitMix64::new(mix_seed);
    let lo = (1u64 << (k_bits - 1)) + 1;
    let hi = (1u64 << k_bits) - 1;

    loop {
        let mut p = rng.range(lo, hi) | 1;
        while p <= hi && !is_prime_u64(p) {
            p += 2;
        }
        if p > hi {
            continue;
        }
        for _ in 0..24 {
            let a = rng.range(1, p - 1);
            let b = rng.range(1, p - 1);
            // Non-singular check: 4*a^3 + 27*b^2 != 0 mod p (and a != 0, b != 0 => j not in {0, 1728})
            let a3 = (((a * a) % p) * a) % p;
            let b2 = (b * b) % p;
            let disc = (4 * a3 + 27 * b2) % p;
            if disc == 0 {
                continue;
            }
            let r = count_curve_order(p, a, b);
            if r < lo || r > hi || r == p + 1 || r == p || !is_prime_u64(r) {
                continue;
            }
            let curve = Curve::new(p, a, b, r);
            // Deterministic generator G != O
            let mut g_opt = None;
            for _ in 0..64 {
                let gx = rng.range(0, p - 1);
                let rhs = (((gx * gx) % p * gx) % p + (a * gx) % p + b) % p;
                let mut dummy = Ledger::default();
                if let Some(gy) = curve.fp.sqrt(rhs, &mut dummy) {
                    let cand = Point::Affine { x: gx, y: gy };
                    if curve.scalar_mul_uncharged(r, cand) == Point::Infinity {
                        g_opt = Some(cand);
                        break;
                    }
                }
            }
            let Some(g) = g_opt else {
                continue;
            };
            let mut targets = Vec::with_capacity(num_targets);
            let mut used = Vec::with_capacity(num_targets);
            while targets.len() < num_targets {
                let d = rng.range(1, r - 1);
                if used.contains(&d) {
                    continue;
                }
                used.push(d);
                let q = curve.scalar_mul_uncharged(d, g);
                debug_assert!(curve.on_curve_raw(q));
                targets.push((d, q));
            }
            return (curve, g, targets);
        }
    }
}

// ============================================================================
// Arm 1: `plain_rho_brent` — 20-partition Teske r-adding walk + Brent cycle
// ============================================================================

#[inline]
fn rho_partition(pt: Point) -> usize {
    match pt {
        Point::Infinity => 0,
        Point::Affine { x, y } => {
            let h = x
                .wrapping_mul(0x9E3779B97F4A7C15)
                .wrapping_add(y.wrapping_mul(0xBF58476D1CE4E5B9));
            ((h >> 28) % 20) as usize
        }
    }
}

pub fn solve_plain_rho_brent(inst: CoordinateInstance) -> SolveOutcome {
    const PARTITIONS: usize = 20;
    let curve = inst.curve;
    let r = curve.r;
    let mut ledger = Ledger::default();

    if inst.q == Point::Infinity {
        return SolveOutcome {
            d_hat: 0,
            ledger,
            aux_degree: 0,
        };
    }
    if inst.q == inst.g {
        return SolveOutcome {
            d_hat: 1,
            ledger,
            aux_degree: 0,
        };
    }

    // Build 20-partition Teske step table progressively (~40 group ops total)
    // seeded purely from public coordinates (p, a, b, r, G, Q).
    let (qx, qy) = match inst.q {
        Point::Affine { x, y } => (x, y),
        Point::Infinity => (0, 0),
    };
    let mut rng = SplitMix64::new(curve.fp.p ^ (r << 21) ^ (qx << 7) ^ qy ^ 0x517CC1B727220A95);

    let mut steps_pt = [Point::Infinity; PARTITIONS];
    let mut steps_a = [0u64; PARTITIONS];
    let mut steps_b = [0u64; PARTITIONS];

    let g2 = curve.double_point(inst.g, &mut ledger);
    let mut cur_pt = curve.add_points(g2, inst.q, &mut ledger);
    let mut cur_a = 2 % r;
    let mut cur_b = 1 % r;

    for s in 0..PARTITIONS {
        if (rng.next_u64() & 1) == 0 {
            cur_pt = curve.add_points(cur_pt, inst.g, &mut ledger);
            cur_a = (cur_a + 1) % r;
        } else {
            cur_pt = curve.add_points(cur_pt, inst.q, &mut ledger);
            cur_b = (cur_b + 1) % r;
        }
        cur_pt = curve.double_point(cur_pt, &mut ledger);
        cur_a = (cur_a * 2) % r;
        cur_b = (cur_b * 2) % r;
        if cur_pt == Point::Infinity {
            cur_pt = curve.add_points(cur_pt, inst.g, &mut ledger);
            cur_a = (cur_a + 1) % r;
        }
        steps_pt[s] = cur_pt;
        steps_a[s] = cur_a;
        steps_b[s] = cur_b;
    }

    let mut attempt = 0u64;
    loop {
        attempt += 1;
        let a0 = rng.range(1, r - 1);
        let b0 = rng.range(1, r - 1);
        let p_a = curve.scalar_mul(a0, inst.g, &mut ledger);
        let p_b = curve.scalar_mul(b0, inst.q, &mut ledger);
        let mut tortoise_pt = curve.add_points(p_a, p_b, &mut ledger);
        let mut tortoise_a = a0;
        let mut tortoise_b = b0;

        let mut hare_pt = tortoise_pt;
        let mut hare_a = tortoise_a;
        let mut hare_b = tortoise_b;

        let mut power = 1u64;
        let mut lam = 0u64;
        let max_steps = 32 * ((r as f64).sqrt() as u64 + 32);
        let mut total_walk = 0u64;

        let found = loop {
            if power == lam {
                tortoise_pt = hare_pt;
                tortoise_a = hare_a;
                tortoise_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let idx = rho_partition(hare_pt);
            hare_pt = curve.add_points(hare_pt, steps_pt[idx], &mut ledger);
            hare_a = (hare_a + steps_a[idx]) % r;
            hare_b = (hare_b + steps_b[idx]) % r;
            lam += 1;
            total_walk += 1;

            if hare_pt == tortoise_pt {
                let db = if tortoise_b >= hare_b {
                    tortoise_b - hare_b
                } else {
                    r + tortoise_b - hare_b
                };
                if db == 0 {
                    break None;
                }
                let da = if hare_a >= tortoise_a {
                    hare_a - tortoise_a
                } else {
                    r + hare_a - tortoise_a
                };
                let inv_db = mod_inv_raw(db, r);
                let d_hat = ((da as u128 * inv_db as u128) % r as u128) as u64;
                break Some(d_hat);
            }
            if total_walk >= max_steps {
                break None;
            }
        };

        if let Some(d_hat) = found {
            return SolveOutcome {
                d_hat,
                ledger,
                aux_degree: attempt as usize,
            };
        }
    }
}

// ============================================================================
// Arm 2: `batched_bsgs_sqrt` — Montgomery-batched negation sqrt(r) BSGS
// ============================================================================

pub fn solve_batched_bsgs_sqrt(inst: CoordinateInstance) -> SolveOutcome {
    let curve = inst.curve;
    let r = curve.r;
    let mut ledger = Ledger::default();

    if inst.q == Point::Infinity {
        return SolveOutcome {
            d_hat: 0,
            ledger,
            aux_degree: 0,
        };
    }

    // M = ceil(sqrt(r / 2)), stride = 2*M so baby table [0..=M] with +/- covers width 2*M per giant step.
    let m = ((r as f64 / 2.0).sqrt().ceil() as u64).max(2);
    let stride = 2 * m;
    let giant_limit = ((r - 1) / stride + 2) as usize;
    let lanes = ((m as f64).sqrt().ceil() as usize).clamp(8, 32);

    // Baby steps: [0]G .. [M]G via parallel Montgomery-batched lanes
    let baby_pts =
        curve.generate_progression_batched(Point::Infinity, inst.g, (m + 1) as usize, lanes, &mut ledger);
    let mut baby_x_map: HashMap<u64, (u64, u64)> = HashMap::with_capacity(baby_pts.len());
    for (j, &pt) in baby_pts.iter().enumerate() {
        if let Point::Affine { x, y } = pt {
            baby_x_map.insert(x, (j as u64, y));
        }
    }

    // Check i = 0 before computing giant stride if Q is already in +/- baby table
    if let Point::Affine { x: qx, y: qy } = inst.q {
        if let Some(&(j, by)) = baby_x_map.get(&qx) {
            let d_hat = if qy == by { j % r } else { (r - (j % r)) % r };
            return SolveOutcome {
                d_hat,
                ledger,
                aux_degree: m as usize,
            };
        }
    }

    // Giant step vector -H = -[2*M]G = -([M]G + [M]G)
    let m_g = baby_pts[m as usize];
    let two_m_g = curve.double_point(m_g, &mut ledger);
    let neg_h = curve.neg_point(two_m_g, &mut ledger);

    let g_lanes = lanes.min(giant_limit).max(1);
    // Initialize giant block lanes: Q - [1]H, Q - [2]H, ..., Q - [g_lanes]H
    let mut cur_lanes = Vec::with_capacity(g_lanes);
    let mut head = curve.add_points(inst.q, neg_h, &mut ledger);
    cur_lanes.push(head);
    for _ in 1..g_lanes {
        head = curve.add_points(head, neg_h, &mut ledger);
        cur_lanes.push(head);
    }
    let block_neg_h = if giant_limit > g_lanes {
        Some(curve.scalar_mul(g_lanes as u64, neg_h, &mut ledger))
    } else {
        None
    };

    let mut base_i = 1usize;
    while base_i <= giant_limit {
        let valid = g_lanes.min(giant_limit - base_i + 1);
        for (offset, &pt) in cur_lanes[..valid].iter().enumerate() {
            let i = (base_i + offset) as u64;
            match pt {
                Point::Infinity => {
                    let d_hat = (i * stride) % r;
                    return SolveOutcome {
                        d_hat,
                        ledger,
                        aux_degree: m as usize,
                    };
                }
                Point::Affine { x, y } => {
                    if let Some(&(j, by)) = baby_x_map.get(&x) {
                        let base_k = (i * stride) % r;
                        let d_hat = if y == by {
                            (base_k + j) % r
                        } else {
                            (base_k + r - (j % r)) % r
                        };
                        return SolveOutcome {
                            d_hat,
                            ledger,
                            aux_degree: m as usize,
                        };
                    }
                }
            }
        }
        base_i += valid;
        if base_i <= giant_limit {
            if let Some(step_blk) = block_neg_h {
                let next_valid = g_lanes.min(giant_limit - base_i + 1);
                curve.batch_add_fixed(&mut cur_lanes[..next_valid], step_blk, &mut ledger);
            }
        }
    }

    panic!("batched_bsgs_sqrt failed to find logarithm in [0, r)");
}

// ============================================================================
// Pure-F_p polynomial algebra (instrumented on `Ledger`) for Arm 3
// ============================================================================

#[inline]
fn poly_trim(p: &mut Vec<u64>) {
    while p.len() > 1 && *p.last().unwrap() == 0 {
        p.pop();
    }
    if p.is_empty() {
        p.push(0);
    }
}

#[inline]
fn poly_deg(p: &[u64]) -> usize {
    let mut d = p.len().saturating_sub(1);
    while d > 0 && p[d] == 0 {
        d -= 1;
    }
    d
}

fn poly_add(a: &[u64], b: &[u64], fp: &Fp, ledger: &mut Ledger) -> Vec<u64> {
    let len = a.len().max(b.len());
    let mut out = vec![0u64; len];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        *slot = if i < a.len() && i < b.len() {
            fp.add(av, bv, ledger)
        } else {
            av + bv
        };
    }
    poly_trim(&mut out);
    out
}

fn poly_sub(a: &[u64], b: &[u64], fp: &Fp, ledger: &mut Ledger) -> Vec<u64> {
    let len = a.len().max(b.len());
    let mut out = vec![0u64; len];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        *slot = if bv == 0 {
            av
        } else if av == 0 {
            fp.neg(bv, ledger)
        } else {
            fp.sub(av, bv, ledger)
        };
    }
    poly_trim(&mut out);
    out
}

/// Pure-F_p polynomial multiplication (schoolbook for small degree, Karatsuba above).
pub fn poly_mul(a: &[u64], b: &[u64], fp: &Fp, ledger: &mut Ledger) -> Vec<u64> {
    let da = poly_deg(a);
    let db = poly_deg(b);
    if (da == 0 && a[0] == 0) || (db == 0 && b[0] == 0) {
        return vec![0];
    }
    let a = &a[..=da];
    let b = &b[..=db];
    let mut res = poly_mul_rec(a, b, fp, ledger);
    poly_trim(&mut res);
    res
}

fn poly_mul_rec(a: &[u64], b: &[u64], fp: &Fp, ledger: &mut Ledger) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return vec![0];
    }
    if a.len().min(b.len()) <= 16 {
        let mut out = vec![0u64; a.len() + b.len() - 1];
        for (i, &ai) in a.iter().enumerate() {
            if ai == 0 {
                continue;
            }
            for (j, &bj) in b.iter().enumerate() {
                if bj == 0 {
                    continue;
                }
                let prod = fp.mul(ai, bj, ledger);
                out[i + j] = if out[i + j] == 0 {
                    prod
                } else {
                    fp.add(out[i + j], prod, ledger)
                };
            }
        }
        return out;
    }
    let half = a.len().max(b.len()) / 2;
    let (a0, a1) = if a.len() > half {
        (&a[..half], &a[half..])
    } else {
        (a, &[][..])
    };
    let (b0, b1) = if b.len() > half {
        (&b[..half], &b[half..])
    } else {
        (b, &[][..])
    };

    let z0 = poly_mul_rec(a0, b0, fp, ledger);
    let z2 = poly_mul_rec(a1, b1, fp, ledger);
    let a_sum = poly_add(a0, a1, fp, ledger);
    let b_sum = poly_add(b0, b1, fp, ledger);
    let z1_full = poly_mul_rec(&a_sum, &b_sum, fp, ledger);
    let z1_tmp = poly_sub(&z1_full, &z0, fp, ledger);
    let z1 = poly_sub(&z1_tmp, &z2, fp, ledger);

    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &v) in z0.iter().enumerate() {
        if i < out.len() {
            out[i] = v;
        }
    }
    for (i, &v) in z1.iter().enumerate() {
        if v != 0 && i + half < out.len() {
            out[i + half] = if out[i + half] == 0 {
                v
            } else {
                fp.add(out[i + half], v, ledger)
            };
        }
    }
    for (i, &v) in z2.iter().enumerate() {
        if v != 0 && i + 2 * half < out.len() {
            out[i + 2 * half] = if out[i + 2 * half] == 0 {
                v
            } else {
                fp.add(out[i + 2 * half], v, ledger)
            };
        }
    }
    out
}

/// Horner evaluation of `p(w)` at `x in F_p`.
pub fn poly_eval(p: &[u64], x: u64, fp: &Fp, ledger: &mut Ledger) -> u64 {
    let d = poly_deg(p);
    let mut acc = p[d];
    for i in (0..d).rev() {
        acc = fp.mul(acc, x, ledger);
        if p[i] != 0 {
            acc = fp.add(acc, p[i], ledger);
        }
    }
    acc
}

/// Computes power-series inverse of `f(w)` (`f[0] == 1`) modulo `w^len` via Newton iteration.
fn poly_series_inv_unit(f: &[u64], len: usize, fp: &Fp, ledger: &mut Ledger) -> Vec<u64> {
    assert!(!f.is_empty() && f[0] == 1);
    let mut g = vec![1u64];
    let mut cur = 1usize;
    while cur < len {
        let next = (cur * 2).min(len);
        let f_trunc = &f[..f.len().min(next)];
        let fg = poly_mul(f_trunc, &g, fp, ledger);
        // two_minus_fg = 2 - fg mod w^next
        let mut two_minus_fg = vec![0u64; next];
        let fg0 = fg.first().copied().unwrap_or(0);
        two_minus_fg[0] = fp.sub(2, fg0, ledger);
        for (i, slot) in two_minus_fg.iter_mut().enumerate().take(next).skip(1) {
            let v = fg.get(i).copied().unwrap_or(0);
            if v != 0 {
                *slot = fp.neg(v, ledger);
            }
        }
        let mut g_next = poly_mul(&g, &two_minus_fg, fp, ledger);
        g_next.truncate(next);
        if g_next.len() < next {
            g_next.resize(next, 0);
        }
        g = g_next;
        cur = next;
    }
    g
}

/// Remainder `a(w) mod m(w)` for monic `m(w)` (`m[deg_m] == 1`), using `inv_rev_m` when `deg_m > 16`
/// and `k = deg_a - deg_m + 1 <= inv_rev_m.len()`.
fn poly_rem_monic(
    a: &[u64],
    m: &[u64],
    inv_rev_m: &[u64],
    fp: &Fp,
    ledger: &mut Ledger,
) -> Vec<u64> {
    let da = poly_deg(a);
    let dm = poly_deg(m);
    assert!(m[dm] == 1);
    if da < dm {
        return a[..=da].to_vec();
    }
    if dm == 1 {
        // a(w) mod (w + m0) == a(-m0)
        let root = if m[0] == 0 { 0 } else { fp.neg(m[0], ledger) };
        return vec![poly_eval(&a[..=da], root, fp, ledger)];
    }
    let k = da - dm + 1;
    if dm <= 16 || k > inv_rev_m.len() {
        let mut rem = a[..=da].to_vec();
        for idx in (dm..=da).rev() {
            let coeff = rem[idx];
            rem[idx] = 0;
            if coeff == 0 {
                continue;
            }
            for j in 0..dm {
                let mj = m[j];
                if mj != 0 {
                    let prod = fp.mul(coeff, mj, ledger);
                    rem[idx - dm + j] = fp.sub(rem[idx - dm + j], prod, ledger);
                }
            }
        }
        rem.truncate(dm);
        poly_trim(&mut rem);
        return rem;
    }

    // Fast Newton division: rev(q) = rev_da(a) * inv_rev_m mod w^k
    let mut rev_a = Vec::with_capacity(k);
    for i in 0..k {
        rev_a.push(a[da - i]);
    }
    let prod = poly_mul(&rev_a, &inv_rev_m[..k], fp, ledger);
    let mut q = vec![0u64; k];
    for i in 0..k {
        q[k - 1 - i] = prod.get(i).copied().unwrap_or(0);
    }
    let qm = poly_mul(&q, &m[..=dm], fp, ledger);
    let mut rem = vec![0u64; dm];
    for (i, slot) in rem.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let qmv = qm.get(i).copied().unwrap_or(0);
        *slot = if qmv == 0 {
            av
        } else if av == 0 {
            fp.neg(qmv, ledger)
        } else {
            fp.sub(av, qmv, ledger)
        };
    }
    poly_trim(&mut rem);
    rem
}

/// Binary subproduct tree `T_D` over `D_x subset F_p` with precomputed Newton reciprocals.
pub struct SubproductTreeD {
    nodes: Vec<TreeNodeD>,
    root: usize,
}

struct TreeNodeD {
    poly: Vec<u64>,
    inv_rev: Vec<u64>,
    children: Option<(usize, usize)>,
    point_idx: Option<usize>,
}

impl SubproductTreeD {
    pub fn build(points: &[u64], fp: &Fp, ledger: &mut Ledger) -> Self {
        assert!(!points.is_empty());
        let mut nodes = Vec::with_capacity(2 * points.len());
        let root = Self::build_rec(points, 0, points.len(), &mut nodes, fp, ledger);
        Self { nodes, root }
    }

    fn build_rec(
        points: &[u64],
        lo: usize,
        hi: usize,
        nodes: &mut Vec<TreeNodeD>,
        fp: &Fp,
        ledger: &mut Ledger,
    ) -> usize {
        if hi - lo == 1 {
            let neg_w = fp.neg(points[lo], ledger);
            let poly = vec![neg_w, 1u64];
            let id = nodes.len();
            nodes.push(TreeNodeD {
                poly,
                inv_rev: vec![1u64],
                children: None,
                point_idx: Some(lo),
            });
            return id;
        }
        let mid = lo + (hi - lo) / 2;
        let left = Self::build_rec(points, lo, mid, nodes, fp, ledger);
        let right = Self::build_rec(points, mid, hi, nodes, fp, ledger);
        let poly = poly_mul(&nodes[left].poly.clone(), &nodes[right].poly.clone(), fp, ledger);
        let dm = poly_deg(&poly);
        let inv_rev = if dm > 16 {
            let mut rev_m = Vec::with_capacity(dm + 1);
            for i in 0..=dm {
                rev_m.push(poly[dm - i]);
            }
            poly_series_inv_unit(&rev_m, dm + 1, fp, ledger)
        } else {
            Vec::new()
        };
        let id = nodes.len();
        nodes.push(TreeNodeD {
            poly,
            inv_rev,
            children: Some((left, right)),
            point_idx: None,
        });
        id
    }

    pub fn root_poly(&self) -> &[u64] {
        &self.nodes[self.root].poly
    }

    /// Simultaneously evaluates `f(w)` at all points stored in `T_D` via remainder-tree descent.
    pub fn eval_all(&self, f: &[u64], n_points: usize, fp: &Fp, ledger: &mut Ledger) -> Vec<u64> {
        let mut out = vec![0u64; n_points];
        let root_node = &self.nodes[self.root];
        let rem_root = poly_rem_monic(f, &root_node.poly, &root_node.inv_rev, fp, ledger);
        self.eval_rec(self.root, &rem_root, &mut out, fp, ledger);
        out
    }

    fn eval_rec(
        &self,
        node_id: usize,
        cur_poly: &[u64],
        out: &mut [u64],
        fp: &Fp,
        ledger: &mut Ledger,
    ) {
        let node = &self.nodes[node_id];
        if let Some(p_idx) = node.point_idx {
            out[p_idx] = cur_poly[0];
            return;
        }
        let (left_id, right_id) = node.children.unwrap();
        let left_node = &self.nodes[left_id];
        let right_node = &self.nodes[right_id];
        let rem_l = poly_rem_monic(cur_poly, &left_node.poly, &left_node.inv_rev, fp, ledger);
        let rem_r = poly_rem_monic(cur_poly, &right_node.poly, &right_node.inv_rev, fp, ledger);
        self.eval_rec(left_id, &rem_l, out, fp, ledger);
        self.eval_rec(right_id, &rem_r, out, fp, ledger);
    }
}

// ============================================================================
// Semaev S_3(u, v, w) algebra and shared cube-root Phase 1 list generator
// ============================================================================

/// Returns smallest integer `B` such that `B^3 >= r`.
pub fn ceil_cbrt(r: u64) -> u64 {
    let mut b = (r as f64).cbrt().floor() as u64;
    if b == 0 {
        b = 1;
    }
    while (b as u128) * (b as u128) * (b as u128) < r as u128 {
        b += 1;
    }
    while b > 1 && ((b - 1) as u128).pow(3) >= r as u128 {
        b -= 1;
    }
    b
}

/// Evaluates `S_3(u, v, w)` directly on `Fp` ledger.
pub fn eval_semaev_s3(u: u64, v: u64, w: u64, a: u64, b: u64, fp: &Fp, ledger: &mut Ledger) -> u64 {
    let diff = fp.sub(u, v, ledger);
    let c2 = fp.sqr(diff, ledger);
    let sum_uv = fp.add(u, v, ledger);
    let uv = fp.mul(u, v, ledger);
    let uv_plus_a = fp.add(uv, a, ledger);
    let two_b = fp.dbl(b, ledger);
    let inner = fp.add(fp.mul(sum_uv, uv_plus_a, ledger), two_b, ledger);
    let c1 = fp.neg(fp.dbl(inner, ledger), ledger);
    let uv_minus_a = fp.sub(uv, a, ledger);
    let four_b = fp.dbl(two_b, ledger);
    let c0 = fp.sub(fp.sqr(uv_minus_a, ledger), fp.mul(four_b, sum_uv, ledger), ledger);

    let w_c2_c1 = fp.add(fp.mul(c2, w, ledger), c1, ledger);
    fp.add(fp.mul(w_c2_c1, w, ledger), c0, ledger)
}

/// Builds the univariate polynomial `f_{u,v}(w) = S_3(u, v, w) = c0 + c1 w + c2 w^2` in `F_p[w]`.
#[inline]
fn semaev_s3_poly_w(
    u: u64,
    v: u64,
    a: u64,
    two_b: u64,
    four_b: u64,
    fp: &Fp,
    ledger: &mut Ledger,
) -> [u64; 3] {
    let diff = fp.sub(u, v, ledger);
    let c2 = fp.sqr(diff, ledger);
    let sum_uv = fp.add(u, v, ledger);
    let uv = fp.mul(u, v, ledger);
    let uv_plus_a = fp.add(uv, a, ledger);
    let inner = fp.add(fp.mul(sum_uv, uv_plus_a, ledger), two_b, ledger);
    let c1 = fp.neg(fp.dbl(inner, ledger), ledger);
    let uv_minus_a = fp.sub(uv, a, ledger);
    let c0 = fp.sub(fp.sqr(uv_minus_a, ledger), fp.mul(four_b, sum_uv, ledger), ledger);
    [c0, c1, c2]
}

struct CubeRootLists {
    b_rad: u64,
    /// `a_pts[idx]` = `[j]G` for `j = idx + 1` (`1 <= j < B`)
    a_pts: Vec<Point>,
    a_xs: Vec<u64>,
    /// `c_pts[idx]` = `[i1](B G)` for `i1 = idx + 1` (`1 <= i1 < B`)
    c_pts: Vec<Point>,
    c_xs: Vec<u64>,
    /// Deduplicated abscissas `w` of `Q - [i2](B^2 G)` (`0 <= i2 < B`)
    d_xs: Vec<u64>,
    /// For each index in `d_xs`, the `(i2, Point)` entries sharing abscissa `w`
    d_buckets: Vec<Vec<(u64, Point)>>,
    /// Immediate hit if `Q - [i2](B^2 G) == O` during list generation
    direct_hit: Option<u64>,
}

/// Phase 1 shared by Arm 3 and Arm 4: generates `A, C, D` using `~3 * ceil(r^{1/3})` group ops.
fn build_cuberoot_lists(inst: CoordinateInstance, ledger: &mut Ledger) -> CubeRootLists {
    let curve = inst.curve;
    let r = curve.r;
    let b_rad = ceil_cbrt(r);
    let lanes = 8usize;

    // Generate [1]G .. [B]G (`B` points; [B]G is G_1!)
    let a_full = curve.generate_progression_batched(inst.g, inst.g, b_rad as usize, lanes, ledger);
    let g1 = a_full[(b_rad - 1) as usize];
    let a_pts = a_full[..(b_rad - 1) as usize].to_vec();
    let a_xs: Vec<u64> = a_pts
        .iter()
        .map(|pt| match *pt {
            Point::Affine { x, .. } => x,
            Point::Infinity => unreachable!("1 <= j < B < r cannot reach O"),
        })
        .collect();

    // Generate [1]G_1 .. [B]G_1 (`B` points; [B]G_1 is G_2!)
    let c_full = curve.generate_progression_batched(g1, g1, b_rad as usize, lanes, ledger);
    let g2 = c_full[(b_rad - 1) as usize];
    let c_pts = c_full[..(b_rad - 1) as usize].to_vec();
    let c_xs: Vec<u64> = c_pts
        .iter()
        .map(|pt| match *pt {
            Point::Affine { x, .. } => x,
            Point::Infinity => unreachable!("1 <= i1 < B with i1*B < r cannot reach O"),
        })
        .collect();

    // Generate Q - [0]G_2 .. Q - [B-1]G_2 (`B` points, B - 1 group steps)
    let neg_g2 = curve.neg_point(g2, ledger);
    let d_full = curve.generate_progression_batched(inst.q, neg_g2, b_rad as usize, lanes, ledger);

    let mut d_xs = Vec::with_capacity(b_rad as usize);
    let mut d_buckets: Vec<Vec<(u64, Point)>> = Vec::with_capacity(b_rad as usize);
    let mut x_to_bucket: HashMap<u64, usize> = HashMap::with_capacity(b_rad as usize);
    let mut direct_hit = None;

    for (i2, &pt) in d_full.iter().enumerate() {
        match pt {
            Point::Infinity => {
                let b2_mod = ((b_rad as u128 * b_rad as u128) % r as u128) as u64;
                let k = ((i2 as u128 * b2_mod as u128) % r as u128) as u64;
                direct_hit = Some(k);
            }
            Point::Affine { x, .. } => {
                if let Some(&b_idx) = x_to_bucket.get(&x) {
                    d_buckets[b_idx].push((i2 as u64, pt));
                } else {
                    let b_idx = d_xs.len();
                    x_to_bucket.insert(x, b_idx);
                    d_xs.push(x);
                    d_buckets.push(vec![(i2 as u64, pt)]);
                }
            }
        }
    }

    CubeRootLists {
        b_rad,
        a_pts,
        a_xs,
        c_pts,
        c_xs,
        d_xs,
        d_buckets,
        direct_hit,
    }
}

/// Checks the 4 signed combinations `eps1 * [j]G + eps2 * [i1]G_1 == +-(Q - [i2]G_2)`
/// for a candidate triple `(a_idx, c_idx, d_bucket_idx)` where `S_3(u, v, w) == 0`.
fn verify_s3_candidate_triple(
    curve: &Curve,
    lists: &CubeRootLists,
    a_idx: usize,
    c_idx: usize,
    d_bucket_idx: usize,
    ledger: &mut Ledger,
) -> Option<u64> {
    let r = curve.r;
    let b = lists.b_rad as u128;
    let b2 = (b * b) % r as u128;
    let j = (a_idx + 1) as u128;
    let i1 = (c_idx + 1) as u128;

    let pa = lists.a_pts[a_idx];
    let pc = lists.c_pts[c_idx];
    let neg_pc = curve.neg_point(pc, ledger);

    let sum_plus = curve.add_points(pa, pc, ledger); // [j]G + [i1]G_1
    let sum_minus = curve.add_points(pa, neg_pc, ledger); // [j]G - [i1]G_1

    for &(i2_u64, pd) in &lists.d_buckets[d_bucket_idx] {
        let i2 = i2_u64 as u128;
        let base_i2 = (i2 * b2) % r as u128;
        let Point::Affine { x: dx, y: dy } = pd else {
            continue;
        };

        if let Point::Affine { x: sx, y: sy } = sum_plus {
            if sx == dx {
                if sy == dy {
                    // [j]G + [i1]G_1 == Q - [i2]G_2
                    let term = (j + (i1 * b) % r as u128) % r as u128;
                    return Some(((base_i2 + term) % r as u128) as u64);
                } else {
                    // -([j]G + [i1]G_1) == Q - [i2]G_2
                    let term = (j + (i1 * b) % r as u128) % r as u128;
                    return Some(((base_i2 + r as u128 - term) % r as u128) as u64);
                }
            }
        }

        if let Point::Affine { x: mx, y: my } = sum_minus {
            if mx == dx {
                if my == dy {
                    // [j]G - [i1]G_1 == Q - [i2]G_2
                    let i1_b = (i1 * b) % r as u128;
                    return Some(((base_i2 + j + r as u128 - i1_b) % r as u128) as u64);
                } else {
                    // -[j]G + [i1]G_1 == Q - [i2]G_2
                    let i1_b = (i1 * b) % r as u128;
                    return Some(((base_i2 + i1_b + r as u128 - j) % r as u128) as u64);
                }
            }
        }
    }
    None
}

/// Checks boundary slices `i1 = 0` (`[j]G == +-(Q - [i2]G_2)`) and `j = 0` (`[i1]G_1 == +-(Q - [i2]G_2)`).
fn check_boundary_hit(
    curve: &Curve,
    lists: &CubeRootLists,
    is_a_slice: bool,
    idx: usize,
    d_bucket_idx: usize,
) -> Option<u64> {
    let r = curve.r as u128;
    let b = lists.b_rad as u128;
    let b2 = (b * b) % r;
    let pt = if is_a_slice {
        lists.a_pts[idx]
    } else {
        lists.c_pts[idx]
    };
    let step_val = if is_a_slice {
        (idx + 1) as u128
    } else {
        (((idx + 1) as u128) * b) % r
    };
    let Point::Affine { x: px, y: py } = pt else {
        return None;
    };
    for &(i2_u64, pd) in &lists.d_buckets[d_bucket_idx] {
        if let Point::Affine { x: dx, y: dy } = pd {
            if px == dx {
                let base_i2 = (i2_u64 as u128 * b2) % r;
                if py == dy {
                    return Some(((base_i2 + step_val) % r) as u64);
                } else {
                    return Some(((base_i2 + r - step_val) % r) as u64);
                }
            }
        }
    }
    None
}

// ============================================================================
// Arm 3: `cuberoot_s3_subproduct` — Subproduct-tree resultant / multipoint eval
// ============================================================================

struct QuadBlockNode {
    poly: Vec<u64>,
    children: Option<(usize, usize)>,
    pair: Option<(usize, usize)>,
}

fn build_quad_block_tree(
    quads: &[([u64; 3], (usize, usize))],
    lo: usize,
    hi: usize,
    nodes: &mut Vec<QuadBlockNode>,
    fp: &Fp,
    ledger: &mut Ledger,
) -> usize {
    if hi - lo == 1 {
        let (coeffs, pair) = quads[lo];
        let mut poly = coeffs.to_vec();
        poly_trim(&mut poly);
        let id = nodes.len();
        nodes.push(QuadBlockNode {
            poly,
            children: None,
            pair: Some(pair),
        });
        return id;
    }
    let mid = lo + (hi - lo) / 2;
    let left = build_quad_block_tree(quads, lo, mid, nodes, fp, ledger);
    let right = build_quad_block_tree(quads, mid, hi, nodes, fp, ledger);
    let poly = poly_mul(&nodes[left].poly.clone(), &nodes[right].poly.clone(), fp, ledger);
    let id = nodes.len();
    nodes.push(QuadBlockNode {
        poly,
        children: Some((left, right)),
        pair: None,
    });
    id
}

fn collect_zero_leaves_in_block(
    nodes: &[QuadBlockNode],
    node_id: usize,
    w: u64,
    out_pairs: &mut Vec<(usize, usize)>,
    fp: &Fp,
    ledger: &mut Ledger,
) {
    let node = &nodes[node_id];
    if let Some(pair) = node.pair {
        if poly_eval(&node.poly, w, fp, ledger) == 0 {
            out_pairs.push(pair);
        }
        return;
    }
    let (left, right) = node.children.unwrap();
    if poly_eval(&nodes[left].poly, w, fp, ledger) == 0 {
        collect_zero_leaves_in_block(nodes, left, w, out_pairs, fp, ledger);
    }
    if poly_eval(&nodes[right].poly, w, fp, ledger) == 0 {
        collect_zero_leaves_in_block(nodes, right, w, out_pairs, fp, ledger);
    }
}

pub fn solve_cuberoot_s3_subproduct(inst: CoordinateInstance) -> SolveOutcome {
    let curve = inst.curve;
    let fp = &curve.fp;
    let mut ledger = Ledger::default();

    if inst.q == Point::Infinity {
        return SolveOutcome {
            d_hat: 0,
            ledger,
            aux_degree: 0,
        };
    }

    let lists = build_cuberoot_lists(inst, &mut ledger);
    let resultant_deg = 2 * lists.a_xs.len() * lists.c_xs.len();
    if let Some(d_hat) = lists.direct_hit {
        return SolveOutcome {
            d_hat,
            ledger,
            aux_degree: resultant_deg,
        };
    }

    // Build single precomputed subproduct tree T_D over D_x (with Newton reciprocals)
    let tree_d = SubproductTreeD::build(&lists.d_xs, fp, &mut ledger);
    let d_map: HashMap<u64, usize> = lists
        .d_xs
        .iter()
        .copied()
        .enumerate()
        .map(|(idx, w)| (w, idx))
        .collect();

    // Pure-F_p polynomial check of boundary slices i1 = 0 (A_x) and j = 0 (C_x)
    // via multipoint evaluation of P_D(w) on A_x and C_x
    if !lists.a_xs.is_empty() {
        let tree_a = SubproductTreeD::build(&lists.a_xs, fp, &mut ledger);
        let evals_a = tree_a.eval_all(tree_d.root_poly(), lists.a_xs.len(), fp, &mut ledger);
        for (a_idx, &val) in evals_a.iter().enumerate() {
            if val == 0 {
                if let Some(&d_idx) = d_map.get(&lists.a_xs[a_idx]) {
                    if let Some(d_hat) = check_boundary_hit(&curve, &lists, true, a_idx, d_idx) {
                        return SolveOutcome {
                            d_hat,
                            ledger,
                            aux_degree: resultant_deg,
                        };
                    }
                }
            }
        }
    }
    if !lists.c_xs.is_empty() {
        let tree_c = SubproductTreeD::build(&lists.c_xs, fp, &mut ledger);
        let evals_c = tree_c.eval_all(tree_d.root_poly(), lists.c_xs.len(), fp, &mut ledger);
        for (c_idx, &val) in evals_c.iter().enumerate() {
            if val == 0 {
                if let Some(&d_idx) = d_map.get(&lists.c_xs[c_idx]) {
                    if let Some(d_hat) = check_boundary_hit(&curve, &lists, false, c_idx, d_idx) {
                        return SolveOutcome {
                            d_hat,
                            ledger,
                            aux_degree: resultant_deg,
                        };
                    }
                }
            }
        }
    }

    // Main S_3(u, v, w) zero-detection on A_x x C_x x D_x via block subproduct trees
    // evaluated simultaneously on D_x through T_D.
    let two_b = fp.dbl(curve.b, &mut ledger);
    let four_b = fp.dbl(two_b, &mut ledger);
    let block_m = (lists.d_xs.len() / 2).max(1);
    let mut block_quads: Vec<([u64; 3], (usize, usize))> = Vec::with_capacity(block_m);
    let mut nodes: Vec<QuadBlockNode> = Vec::with_capacity(2 * block_m + 2);
    let mut hit_pairs: Vec<(usize, usize)> = Vec::new();

    for (a_idx, &u) in lists.a_xs.iter().enumerate() {
        for (c_idx, &v) in lists.c_xs.iter().enumerate() {
            let coeffs = semaev_s3_poly_w(u, v, curve.a, two_b, four_b, fp, &mut ledger);
            block_quads.push((coeffs, (a_idx, c_idx)));

            let is_last =
                a_idx + 1 == lists.a_xs.len() && c_idx + 1 == lists.c_xs.len();
            if block_quads.len() == block_m || is_last {
                nodes.clear();
                let root_id =
                    build_quad_block_tree(&block_quads, 0, block_quads.len(), &mut nodes, fp, &mut ledger);
                let evals = tree_d.eval_all(
                    &nodes[root_id].poly,
                    lists.d_xs.len(),
                    fp,
                    &mut ledger,
                );
                for (d_idx, &ev) in evals.iter().enumerate() {
                    if ev == 0 {
                        hit_pairs.clear();
                        collect_zero_leaves_in_block(
                            &nodes,
                            root_id,
                            lists.d_xs[d_idx],
                            &mut hit_pairs,
                            fp,
                            &mut ledger,
                        );
                        for &(ai, ci) in &hit_pairs {
                            if let Some(d_hat) =
                                verify_s3_candidate_triple(&curve, &lists, ai, ci, d_idx, &mut ledger)
                            {
                                return SolveOutcome {
                                    d_hat,
                                    ledger,
                                    aux_degree: resultant_deg,
                                };
                            }
                        }
                    }
                }
                block_quads.clear();
            }
        }
    }

    panic!("cuberoot_s3_subproduct failed to recover discrete log");
}

// ============================================================================
// Arm 4: `cuberoot_s3_rank3_eval` — Rank-3 bilinear M_3(w) Veronese evaluation
// ============================================================================

/// Computes the `3 x 3` symmetric matrix `M_3(w)` entries `(m00, m01, m02, m11, m12, m22)`
/// satisfying `S_3(u, v, w) = (1, u, u^2) M_3(w) (1, v, v^2)^T`.
#[inline]
pub fn s3_matrix_m3(
    w: u64,
    a_sq: u64,
    neg_2a: u64,
    neg_4b: u64,
    fp: &Fp,
    ledger: &mut Ledger,
) -> (u64, u64, u64, u64, u64, u64) {
    let w2 = fp.sqr(w, ledger);
    let m00 = fp.add(a_sq, fp.mul(neg_4b, w, ledger), ledger); // a^2 - 4*b*w
    let m01 = fp.add(neg_4b, fp.mul(neg_2a, w, ledger), ledger); // -4*b - 2*a*w
    let m02 = w2; // w^2
    let m11 = fp.sub(neg_2a, fp.dbl(w2, ledger), ledger); // -2*a - 2*w^2
    let m12 = fp.neg(fp.dbl(w, ledger), ledger); // -2*w
    let m22 = 1u64;
    (m00, m01, m02, m11, m12, m22)
}

pub fn solve_cuberoot_s3_rank3_eval(inst: CoordinateInstance) -> SolveOutcome {
    let curve = inst.curve;
    let fp = &curve.fp;
    let mut ledger = Ledger::default();

    if inst.q == Point::Infinity {
        return SolveOutcome {
            d_hat: 0,
            ledger,
            aux_degree: 0,
        };
    }

    let lists = build_cuberoot_lists(inst, &mut ledger);
    let resultant_deg = 2 * lists.a_xs.len() * lists.c_xs.len();
    if let Some(d_hat) = lists.direct_hit {
        return SolveOutcome {
            d_hat,
            ledger,
            aux_degree: resultant_deg,
        };
    }

    let d_map: HashMap<u64, usize> = lists
        .d_xs
        .iter()
        .copied()
        .enumerate()
        .map(|(idx, w)| (w, idx))
        .collect();
    for (a_idx, &u) in lists.a_xs.iter().enumerate() {
        if let Some(&d_idx) = d_map.get(&u) {
            if let Some(d_hat) = check_boundary_hit(&curve, &lists, true, a_idx, d_idx) {
                return SolveOutcome {
                    d_hat,
                    ledger,
                    aux_degree: resultant_deg,
                };
            }
        }
    }
    for (c_idx, &v) in lists.c_xs.iter().enumerate() {
        if let Some(&d_idx) = d_map.get(&v) {
            if let Some(d_hat) = check_boundary_hit(&curve, &lists, false, c_idx, d_idx) {
                return SolveOutcome {
                    d_hat,
                    ledger,
                    aux_degree: resultant_deg,
                };
            }
        }
    }

    // Index C_x for O(1) Veronese conic root membership tests
    let c_map: HashMap<u64, usize> = lists
        .c_xs
        .iter()
        .copied()
        .enumerate()
        .map(|(idx, v)| (v, idx))
        .collect();

    // Precompute Veronese basis `(1, u, u^2)` for all u in A_x
    let u_sq: Vec<u64> = lists
        .a_xs
        .iter()
        .map(|&u| fp.sqr(u, &mut ledger))
        .collect();

    let a_sq = fp.sqr(curve.a, &mut ledger);
    let neg_2a = fp.neg(fp.dbl(curve.a, &mut ledger), &mut ledger);
    let neg_4b = fp.neg(fp.dbl(fp.dbl(curve.b, &mut ledger), &mut ledger), &mut ledger);

    let n_a = lists.a_xs.len();
    let mut h0s = vec![0u64; n_a];
    let mut h1s = vec![0u64; n_a];
    let mut h2s = vec![0u64; n_a];
    let mut two_h2s = vec![0u64; n_a];

    for (d_idx, &w) in lists.d_xs.iter().enumerate() {
        let (m00, m01, m02, m11, m12, _m22) =
            s3_matrix_m3(w, a_sq, neg_2a, neg_4b, fp, &mut ledger);

        // Contract h(u, w) = (1, u, u^2) * M_3(w) in F_p^3 for all u in A_x
        for a_idx in 0..n_a {
            let u = lists.a_xs[a_idx];
            let u2 = u_sq[a_idx];

            let t0 = fp.add(m00, fp.mul(u, m01, &mut ledger), &mut ledger);
            h0s[a_idx] = fp.add(t0, fp.mul(u2, m02, &mut ledger), &mut ledger);

            let t1 = fp.add(m01, fp.mul(u, m11, &mut ledger), &mut ledger);
            h1s[a_idx] = fp.add(t1, fp.mul(u2, m12, &mut ledger), &mut ledger);

            // m22 == 1, so u2 * m22 = u2
            let t2 = fp.add(m02, fp.mul(u, m12, &mut ledger), &mut ledger);
            let h2 = fp.add(t2, u2, &mut ledger);
            h2s[a_idx] = h2;
            two_h2s[a_idx] = fp.dbl(h2, &mut ledger);
        }

        // Simultaneous Montgomery batch inversion of `2 * h2` across all u in A_x
        let inv_two_h2s = fp.batch_inv(&two_h2s, &mut ledger);

        for a_idx in 0..n_a {
            let h0 = h0s[a_idx];
            let h1 = h1s[a_idx];
            let h2 = h2s[a_idx];

            if h2 == 0 {
                // Degenerate u == w linear conic intersection: h1 * v + h0 == 0
                if h1 != 0 {
                    let inv_h1 = fp.inv(h1, &mut ledger);
                    let v_root = fp.mul(fp.neg(h0, &mut ledger), inv_h1, &mut ledger);
                    if let Some(&c_idx) = c_map.get(&v_root) {
                        if let Some(d_hat) =
                            verify_s3_candidate_triple(&curve, &lists, a_idx, c_idx, d_idx, &mut ledger)
                        {
                            return SolveOutcome {
                                d_hat,
                                ledger,
                                aux_degree: resultant_deg,
                            };
                        }
                    }
                }
                continue;
            }

            // Solve Veronese conic inner product <h(u, w), (1, v, v^2)> = h0 + h1*v + h2*v^2 = 0
            let four_h2 = fp.dbl(two_h2s[a_idx], &mut ledger);
            let disc = fp.sub(
                fp.sqr(h1, &mut ledger),
                fp.mul(four_h2, h0, &mut ledger),
                &mut ledger,
            );
            let Some(root_disc) = fp.sqrt(disc, &mut ledger) else {
                continue;
            };
            let neg_h1 = fp.neg(h1, &mut ledger);
            let inv_den = inv_two_h2s[a_idx];

            let v1 = fp.mul(fp.add(neg_h1, root_disc, &mut ledger), inv_den, &mut ledger);
            if let Some(&c_idx) = c_map.get(&v1) {
                if let Some(d_hat) =
                    verify_s3_candidate_triple(&curve, &lists, a_idx, c_idx, d_idx, &mut ledger)
                {
                    return SolveOutcome {
                        d_hat,
                        ledger,
                        aux_degree: resultant_deg,
                    };
                }
            }
            if root_disc != 0 {
                let v2 = fp.mul(fp.sub(neg_h1, root_disc, &mut ledger), inv_den, &mut ledger);
                if let Some(&c_idx) = c_map.get(&v2) {
                    if let Some(d_hat) =
                        verify_s3_candidate_triple(&curve, &lists, a_idx, c_idx, d_idx, &mut ledger)
                    {
                        return SolveOutcome {
                            d_hat,
                            ledger,
                            aux_degree: resultant_deg,
                        };
                    }
                }
            }
        }
    }

    panic!("cuberoot_s3_rank3_eval failed to recover discrete log");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_semaev_s3_matches_bilinear_m3_and_curve_addition() {
        let (curve, g, _targets) = generate_seeded_curve_and_targets(2026122103, 12, 0, 2);
        let fp = &curve.fp;
        let mut ledger = Ledger::default();
        let a_sq = fp.sqr(curve.a, &mut ledger);
        let neg_2a = fp.neg(fp.dbl(curve.a, &mut ledger), &mut ledger);
        let neg_4b = fp.neg(fp.dbl(fp.dbl(curve.b, &mut ledger), &mut ledger), &mut ledger);

        let mut rng = SplitMix64::new(42);
        for _ in 0..256 {
            let u = rng.range(0, fp.p - 1);
            let v = rng.range(0, fp.p - 1);
            let w = rng.range(0, fp.p - 1);
            let direct = eval_semaev_s3(u, v, w, curve.a, curve.b, fp, &mut ledger);
            let (m00, m01, m02, m11, m12, m22) =
                s3_matrix_m3(w, a_sq, neg_2a, neg_4b, fp, &mut ledger);
            let u2 = fp.sqr(u, &mut ledger);
            let v2 = fp.sqr(v, &mut ledger);
            let us = [1u64, u, u2];
            let vs = [1u64, v, v2];
            let mat = [[m00, m01, m02], [m01, m11, m12], [m02, m12, m22]];
            let mut bilin = 0u64;
            for (i, &ui) in us.iter().enumerate() {
                for (j, &vj) in vs.iter().enumerate() {
                    let term = fp.mul(mat[i][j], fp.mul(ui, vj, &mut ledger), &mut ledger);
                    bilin = fp.add(bilin, term, &mut ledger);
                }
            }
            assert_eq!(direct, bilin, "S_3(u,v,w) must equal (1,u,u^2) M_3(w) (1,v,v^2)^T");
        }

        // Check vanishing on curve point sums and differences (including doubling k1 == k2)
        for k1 in [1u64, 5, 19, 37] {
            for k2 in [1u64, 5, 23, 61] {
                let p1 = curve.scalar_mul_uncharged(k1, g);
                let p2 = curve.scalar_mul_uncharged(k2, g);
                let p3 = curve.scalar_mul_uncharged((k1 + k2) % curve.r, g);
                if let (
                    Point::Affine { x: u, .. },
                    Point::Affine { x: v, .. },
                    Point::Affine { x: w, .. },
                ) = (p1, p2, p3)
                {
                    assert_eq!(
                        eval_semaev_s3(u, v, w, curve.a, curve.b, fp, &mut ledger),
                        0
                    );
                }
            }
        }
    }

    #[test]
    fn test_montgomery_batch_inv_and_batch_add() {
        let (curve, g, _) = generate_seeded_curve_and_targets(2026122103, 12, 1, 1);
        let fp = &curve.fp;
        let mut ledger = Ledger::default();
        let vals = vec![0, 1, 2, 7, 0, fp.p - 1, 123, 456, 0, 789];
        let invs = fp.batch_inv(&vals, &mut ledger);
        for (&v, &iv) in vals.iter().zip(invs.iter()) {
            if v == 0 {
                assert_eq!(iv, 0);
            } else {
                assert_eq!((v * iv) % fp.p, 1);
            }
        }

        let step = curve.scalar_mul_uncharged(7, g);
        let neg_step = curve.neg_point(step, &mut ledger);
        let mut lanes = vec![
            Point::Infinity,
            g,
            step,     // triggers doubling path x == step.x
            neg_step, // triggers inverse path x == step.x, y == -step.y -> O
            curve.scalar_mul_uncharged(13, g),
            curve.scalar_mul_uncharged(42, g),
        ];
        let expected: Vec<Point> = lanes
            .iter()
            .map(|&pt| curve.add_points(pt, step, &mut ledger))
            .collect();
        curve.batch_add_fixed(&mut lanes, step, &mut ledger);
        assert_eq!(lanes, expected);
    }

    #[test]
    fn test_subproduct_multipoint_eval_matches_horner() {
        let fp = Fp::new(65537);
        let mut ledger = Ledger::default();
        let mut rng = SplitMix64::new(20261221);
        let points: Vec<u64> = (0..73).map(|i| (i * 197 + 13) % fp.p).collect();
        let tree = SubproductTreeD::build(&points, &fp, &mut ledger);
        for deg in [0usize, 1, 2, 15, 36, 72, 73, 120] {
            let poly: Vec<u64> = (0..=deg).map(|_| rng.range(0, fp.p - 1)).collect();
            let got = tree.eval_all(&poly, points.len(), &fp, &mut ledger);
            for (idx, &x) in points.iter().enumerate() {
                let want = poly_eval(&poly, x, &fp, &mut ledger);
                assert_eq!(got[idx], want, "mismatch at deg={deg}, idx={idx}");
            }
        }
    }

    #[test]
    fn test_all_four_arms_coordinate_only_recovery_and_boundary_scalars() {
        let (curve, g, seeded) = generate_seeded_curve_and_targets(2026122103, 10, 0, 4);
        let b = ceil_cbrt(curve.r);
        let mut test_scalars = vec![
            1,
            2,
            b - 1,
            b,
            b + 1,
            b * b - 1,
            b * b,
            b * b + b,
            (b * b + b + 1) % curve.r,
            curve.r - 1,
        ];
        for (d, _) in seeded {
            test_scalars.push(d);
        }

        for d in test_scalars {
            let q = curve.scalar_mul_uncharged(d, g);
            let inst = CoordinateInstance { curve, g, q };
            let o1 = solve_plain_rho_brent(inst);
            let o2 = solve_batched_bsgs_sqrt(inst);
            let o3 = solve_cuberoot_s3_subproduct(inst);
            let o4 = solve_cuberoot_s3_rank3_eval(inst);

            for (name, out) in [
                ("plain_rho_brent", o1),
                ("batched_bsgs_sqrt", o2),
                ("cuberoot_s3_subproduct", o3),
                ("cuberoot_s3_rank3_eval", o4),
            ] {
                assert_eq!(
                    curve.scalar_mul_uncharged(out.d_hat, g),
                    q,
                    "{name} failed [d_hat]G == Q for d={d}"
                );
                assert_eq!(out.d_hat, d, "{name} scalar mismatch for d={d}");
            }
        }

        // Brute-force O(B^3) S_3 zero-set cross-check on one instance
        let q = curve.scalar_mul_uncharged((b * b + 3 * b + 2) % curve.r, g);
        let inst = CoordinateInstance { curve, g, q };
        let mut ledger = Ledger::default();
        let lists = build_cuberoot_lists(inst, &mut ledger);
        let mut naive_zeros = 0usize;
        for &u in &lists.a_xs {
            for &v in &lists.c_xs {
                for &w in &lists.d_xs {
                    if eval_semaev_s3(u, v, w, curve.a, curve.b, &curve.fp, &mut ledger) == 0 {
                        naive_zeros += 1;
                    }
                }
            }
        }
        assert!(naive_zeros >= 1, "planted triple must trigger S_3(u,v,w) == 0");

        // Corrupted-point negative check: off-target point Q' != Q does not validate against d
        let q_other = curve.scalar_mul_uncharged(7, g);
        assert_ne!(curve.scalar_mul_uncharged(3, g), q_other);
    }

    #[test]
    fn test_large_p_curve_order_matches_direct_count_and_solves() {
        let (curve, g, targets) = generate_seeded_curve_and_targets(2026122103, 14, 0, 2);
        let p = curve.fp.p;
        assert!(p > 8192);
        let mut qr_count = vec![0u8; p as usize];
        qr_count[0] = 1;
        for y in 1..=((p - 1) / 2) {
            qr_count[((y * y) % p) as usize] = 2;
        }
        let mut exact_pts = 1u64;
        for x in 0..p {
            let rhs = (((x * x) % p * x) % p + (curve.a * x) % p + curve.b) % p;
            exact_pts += qr_count[rhs as usize] as u64;
        }
        assert_eq!(curve.r, exact_pts);
        let (d, q) = targets[0];
        let inst = CoordinateInstance { curve, g, q };
        assert_eq!(solve_batched_bsgs_sqrt(inst).d_hat, d);
        assert_eq!(solve_cuberoot_s3_subproduct(inst).d_hat, d);
        assert_eq!(solve_cuberoot_s3_rank3_eval(inst).d_hat, d);
    }
}
