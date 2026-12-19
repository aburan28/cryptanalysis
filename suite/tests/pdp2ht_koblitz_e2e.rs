//! End-to-end Koblitz binary-curve `GF(2^n)` (`n = 19, 23, 29`) index-calculus solver
//! backed by the Blackwell `sm_120` CUDA `PDP2ht` kernel (`suite/cuda/pdp2ht_kernel.cu`).
//!
//! # Standalone GPU build & run (zero cargo lock contention)
//! ```bash
//! rustc --test --edition 2021 -O --cfg pdp2ht_cuda \
//!     suite/tests/pdp2ht_koblitz_e2e.rs \
//!     -C link-arg=/tmp/opencode/pdp2ht_cuda/pdp2ht_kernel.o \
//!     -L native=/usr/local/cuda/lib64 -l cudart -l stdc++ \
//!     -o /tmp/opencode/pdp2ht_koblitz_e2e
//! /tmp/opencode/pdp2ht_koblitz_e2e --nocapture --test-threads=1
//! ```
//!
//! Without `--cfg pdp2ht_cuda`, the crate compiles and passes all CPU reference tests
//! (field/curve arithmetic, half-trace tables, CPU `PDP2ht` solver, sparse Gaussian
//! elimination mod `r`, and end-to-end `n = 19` discrete-log recovery) with zero
//! external dependencies.

#![allow(unexpected_cfgs)]

use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc;
use std::time::Instant;

// ============================================================================
// 1. Exact GF(2^n) field arithmetic (odd n <= 63)
// ============================================================================

/// CLMUL-accelerated exact GF(2^n) multiplication for n <= 32: one `clmul.lo`
/// for the (degree <= 62) product, then fold the top bits back through the
/// modulus -- the same reduction as the SMALL_N branch of the CUDA kernel's
/// `gf_mul`, bit-identical results. Runtime-detected with a cached flag;
/// non-x86_64 or missing `pclmulqdq` falls back to the bit-loop below.
#[cfg(target_arch = "x86_64")]
mod pclmul {
    use std::arch::x86_64::*;
    use std::sync::atomic::{AtomicU8, Ordering};

    static CACHE: AtomicU8 = AtomicU8::new(0); // 0 = unknown, 1 = yes, 2 = no

    pub fn available() -> bool {
        match CACHE.load(Ordering::Relaxed) {
            1 => true,
            2 => false,
            _ => {
                let ok = is_x86_feature_detected!("pclmulqdq");
                CACHE.store(if ok { 1 } else { 2 }, Ordering::Relaxed);
                ok
            }
        }
    }

    #[inline(always)]
    unsafe fn clmul_lo(a: u64, b: u64) -> u64 {
        let v: u128 = std::mem::transmute(_mm_clmulepi64_si128::<0x00>(
            _mm_cvtsi64_si128(a as i64),
            _mm_cvtsi64_si128(b as i64),
        ));
        v as u64
    }

    #[target_feature(enable = "pclmulqdq")]
    pub unsafe fn mul_n32(a: u64, b: u64, n: u32, mask: u64, mod_low: u64) -> u64 {
        let mut x = clmul_lo(a, b);
        let mut t = x >> n;
        while t != 0 {
            x = (x & mask) ^ clmul_lo(t, mod_low);
            t = x >> n;
        }
        x
    }

    /// Branchless reduction for a binomial low part, `mod_low == x^k + 1`
    /// with `2k <= n` (the Koblitz benchmark moduli `x^29+x^2+1` and
    /// `x^23+x^5+1` are both of this form). The product `a*b` for `n <= 32`
    /// fits the 64-bit `clmul_lo`, and each fold `(t << k) ^ t` is then a
    /// shift-XOR instead of a second CLMUL. After two folds the value is
    /// provably below `2^n` (fold 1 leaves `< 2^(n+k)`, fold 2 `< 2^n` since
    /// `2k <= n`); the third fold is a no-op kept as a safety margin.
    /// Bit-identical to `mul_n32` for the same inputs.
    #[target_feature(enable = "pclmulqdq")]
    pub unsafe fn mul_n32_binom(a: u64, b: u64, n: u32, mask: u64, k: u32) -> u64 {
        let x = clmul_lo(a, b);
        let r1 = (x & mask) ^ ((x >> n) << k) ^ (x >> n);
        let r2 = (r1 & mask) ^ ((r1 >> n) << k) ^ (r1 >> n);
        (r2 & mask) ^ ((r2 >> n) << k) ^ (r2 >> n)
    }

    /// Branchless reduction for a sparse low part, `deg(mod_low) <= n/2`.
    /// Fold 1 leaves `< 2^(n+d)`, fold 2 `< 2^n` since `2d <= n`; the third
    /// fold is a no-op safety margin. Bit-identical to `mul_n32`.
    #[target_feature(enable = "pclmulqdq")]
    pub unsafe fn mul_n32_sparse(a: u64, b: u64, n: u32, mask: u64, mod_low: u64) -> u64 {
        let x = clmul_lo(a, b);
        let r1 = (x & mask) ^ clmul_lo(x >> n, mod_low);
        let r2 = (r1 & mask) ^ clmul_lo(r1 >> n, mod_low);
        (r2 & mask) ^ clmul_lo(r2 >> n, mod_low)
    }
}

#[derive(Clone, Copy, Debug)]
struct Gf2n {
    n: u32,
    mod_full: u64,
    mod_low: u64,
    mask: u64,
    /// 0 = generic CLMUL reduction loop; 1 = binomial fold (`spec_k` = k);
    /// 2 = sparse CLMUL folds. See `pclmul::mul_n32_binom`/`mul_n32_sparse`.
    spec: u8,
    spec_k: u32,
}

impl Gf2n {
    fn new(n: u32, mod_full: u64) -> Self {
        assert!(
            (3..=63).contains(&n) && n % 2 == 1,
            "n must be odd in 3..=63"
        );
        let mask = (1u64 << n) - 1;
        let mod_low = mod_full & mask;
        assert_eq!(mod_full >> n, 1, "mod_full must have degree n");
        // Choose a branchless specialization when the reduction folds are
        // provably exact in two steps (plus a no-op third fold):
        //   binomial mod_low = x^k+1 with 2k <= n  -> shift-XOR folds;
        //   deg(mod_low) <= n/2                    -> CLMUL folds.
        // Everything else keeps the generic loop.
        let deg_low = 64 - mod_low.leading_zeros();
        let (spec, spec_k) = if mod_low.count_ones() == 2 && (mod_low & 1) != 0 {
            let k = deg_low - 1;
            if 2 * k <= n {
                (1, k)
            } else {
                (0, 0)
            }
        } else if mod_low != 0 && deg_low - 1 <= n / 2 {
            (2, 0)
        } else {
            (0, 0)
        };
        Self {
            n,
            mod_full,
            mod_low,
            mask,
            spec,
            spec_k,
        }
    }

    #[inline]
    fn mul(&self, a: u64, b: u64) -> u64 {
        #[cfg(target_arch = "x86_64")]
        if self.n <= 32 && pclmul::available() {
            // SAFETY: the runtime feature check above guarantees pclmulqdq.
            return unsafe {
                match self.spec {
                    1 => pclmul::mul_n32_binom(a, b, self.n, self.mask, self.spec_k),
                    2 => pclmul::mul_n32_sparse(a, b, self.n, self.mask, self.mod_low),
                    _ => pclmul::mul_n32(a, b, self.n, self.mask, self.mod_low),
                }
            };
        }
        let mut r = 0u64;
        let hi_bit = 1u64 << (self.n - 1);
        let mut b = b;
        let mut a = a;
        while b != 0 {
            if (b & 1) != 0 {
                r ^= a;
            }
            let hi = (a & hi_bit) != 0;
            a = (a << 1) & self.mask;
            if hi {
                a ^= self.mod_low;
            }
            b >>= 1;
        }
        r
    }

    #[inline]
    fn sqr(&self, a: u64) -> u64 {
        self.mul(a, a)
    }

    fn inv(&self, a: u64) -> u64 {
        if a == 0 {
            return 0;
        }
        // Itoh-Tsujii / square-and-multiply: a^(2^n - 2)
        let mut r = 1u64;
        let mut b = a;
        for _ in 1..self.n {
            b = self.sqr(b);
            r = self.mul(r, b);
        }
        r
    }

    /// Montgomery batch inversion in place; zeros are left as zero.
    fn batch_inv(&self, vals: &mut [u64], prefix: &mut Vec<u64>) {
        let m = vals.len();
        if m == 0 {
            return;
        }
        prefix.clear();
        prefix.reserve(m);
        let mut acc = 1u64;
        for &v in vals.iter() {
            if v != 0 {
                acc = self.mul(acc, v);
            }
            prefix.push(acc);
        }
        let mut inv = self.inv(acc);
        for i in (0..m).rev() {
            let v = vals[i];
            if v == 0 {
                continue;
            }
            let prev = if i > 0 { prefix[i - 1] } else { 1 };
            vals[i] = self.mul(inv, prev);
            inv = self.mul(inv, v);
        }
    }

    fn sqrt(&self, a: u64) -> u64 {
        let mut r = a;
        for _ in 1..self.n {
            r = self.sqr(r);
        }
        r
    }

    fn trace(&self, a: u64) -> u32 {
        let mut r = 0u64;
        let mut t = a;
        for _ in 0..self.n {
            r ^= t;
            t = self.sqr(t);
        }
        (r & 1) as u32
    }

    fn half_trace(&self, a: u64) -> u64 {
        let mut r = 0u64;
        let mut t = a;
        for _ in 0..=self.n / 2 {
            r ^= t;
            t = self.sqr(self.sqr(t));
        }
        r
    }
}

// ============================================================================
// 2. Koblitz curve E_a(GF(2^n)): y^2 + x y = x^3 + a x^2 + 1
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Point {
    Inf,
    Affine { x: u64, y: u64 },
}

#[derive(Clone, Debug)]
struct KoblitzCurve {
    field: Gf2n,
    a2: u64,
    group_order: u64,
    /// Odd part of `#E` (for `a2 = 1`, `#E = 2 * odd_order`, cyclic when squarefree).
    odd_order: u64,
    /// Largest prime factor of `#E`.
    r: u64,
    /// Cofactor `group_order / r`.
    cofactor: u64,
    /// Odd cofactor `odd_order / r` (`1` for `n = 19, 23`; `6323` for `n = 29`).
    h_odd: u64,
    /// Generator of the cyclic index-2 subgroup of order `odd_order`.
    g_odd: Point,
    /// Generator `G = [h_odd]G_odd` of the prime-order subgroup `<G>` of order `r`.
    g: Point,
}

impl KoblitzCurve {
    fn new(n: u32, mod_full: u64, a2: u64) -> Self {
        assert!(a2 <= 1, "Koblitz parameter a2 must be 0 or 1");
        let field = Gf2n::new(n, mod_full);
        let group_order = koblitz_group_order(n, a2);
        let two_part = 1u64 << group_order.trailing_zeros();
        let odd_order = group_order / two_part;
        let odd_primes = distinct_prime_factors(odd_order);
        let r = *odd_primes
            .last()
            .expect("odd_order must have a prime factor");
        let cofactor = group_order / r;
        let h_odd = odd_order / r;
        assert_eq!(gcd_u64(cofactor, r), 1, "cofactor must be coprime to r");

        let mut curve = Self {
            field,
            a2,
            group_order,
            odd_order,
            r,
            cofactor,
            h_odd,
            g_odd: Point::Inf,
            g: Point::Inf,
        };

        // Deterministically locate a generator `g_odd` of the cyclic subgroup of order `odd_order`,
        // then set `g = [h_odd]g_odd` as the generator of the prime-order subgroup `<G>` of order `r`.
        for x in 1u64..=field.mask {
            if let Some(y) = curve.lift_canonical(x) {
                let p = Point::Affine { x, y };
                let cand = curve.scalar_mul(p, two_part);
                if cand == Point::Inf || curve.scalar_mul(cand, odd_order) != Point::Inf {
                    continue;
                }
                let is_full_gen = odd_primes
                    .iter()
                    .all(|&q| curve.scalar_mul(cand, odd_order / q) != Point::Inf);
                if is_full_gen {
                    curve.g_odd = cand;
                    curve.g = curve.scalar_mul(cand, h_odd);
                    break;
                }
            }
        }
        assert_ne!(
            curve.g_odd,
            Point::Inf,
            "failed to find odd-subgroup generator"
        );
        assert_ne!(
            curve.g,
            Point::Inf,
            "failed to find prime-subgroup generator"
        );
        assert_eq!(curve.scalar_mul(curve.g, r), Point::Inf);
        curve
    }

    fn is_on_curve(&self, p: Point) -> bool {
        match p {
            Point::Inf => true,
            Point::Affine { x, y } => {
                let lhs = self.field.sqr(y) ^ self.field.mul(x, y);
                let x2 = self.field.sqr(x);
                let rhs = self.field.mul(x2, x ^ self.a2) ^ 1;
                lhs == rhs
            }
        }
    }

    /// Canonical lift of x != 0 to y on y^2 + x y = x^3 + a2 x^2 + 1.
    /// Returns the smaller of the two roots {y, y ^ x}.
    fn lift_canonical(&self, x: u64) -> Option<u64> {
        if x == 0 {
            return Some(1);
        }
        let x2 = self.field.sqr(x);
        let rhs = self.field.mul(x2, x ^ self.a2) ^ 1;
        let z = self.field.mul(rhs, self.field.inv(x2));
        if self.field.trace(z) != 0 {
            return None;
        }
        let y0 = self.field.mul(x, self.field.half_trace(z));
        let y1 = y0 ^ x;
        Some(y0.min(y1))
    }

    #[inline]
    fn neg(&self, p: Point) -> Point {
        match p {
            Point::Inf => Point::Inf,
            Point::Affine { x, y } => Point::Affine { x, y: y ^ x },
        }
    }

    fn double(&self, p: Point) -> Point {
        match p {
            Point::Inf => Point::Inf,
            Point::Affine { x, y } => {
                if x == 0 {
                    return Point::Inf;
                }
                let lam = x ^ self.field.mul(y, self.field.inv(x));
                let x3 = self.field.sqr(lam) ^ lam ^ self.a2;
                let y3 = self.field.sqr(x) ^ self.field.mul(lam ^ 1, x3);
                Point::Affine { x: x3, y: y3 }
            }
        }
    }

    fn add(&self, p: Point, q: Point) -> Point {
        match (p, q) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
                if x1 == x2 {
                    if y1 == y2 {
                        return self.double(p);
                    }
                    return Point::Inf;
                }
                let lam = self.field.mul(y1 ^ y2, self.field.inv(x1 ^ x2));
                let x3 = self.field.sqr(lam) ^ lam ^ x1 ^ x2 ^ self.a2;
                let y3 = self.field.mul(lam, x1 ^ x3) ^ x3 ^ y1;
                Point::Affine { x: x3, y: y3 }
            }
        }
    }

    fn scalar_mul(&self, mut base: Point, mut k: u64) -> Point {
        let mut acc = Point::Inf;
        while k != 0 {
            if (k & 1) != 0 {
                acc = self.add(acc, base);
            }
            base = self.double(base);
            k >>= 1;
        }
        acc
    }

    /// Generate `count` affine target points `base_point + [a_i]G_odd`.
    ///
    /// Each lane's walk is independent of every other lane's: the Montgomery
    /// batch inversion in the serial loop only amortises the inversions, and
    /// a field element's inverse is unique, so inverting each lane's own
    /// denominator -- chunked per thread, exactly as `batch_inv` would --
    /// yields bit-identical points. `walk_parallel` therefore runs the lanes
    /// on thread-local chunks with chunk-local batch inversions and writes
    /// each cell directly to its round-major output position, falling back to
    /// the exact serial walk if any cell is skipped (rare by design). Small
    /// batches stay on the serial path, where thread spawns would not pay for
    /// themselves.
    fn generate_target_batch(
        &self,
        base_point: Point,
        start_scalar: u64,
        count: usize,
    ) -> (Vec<u64>, Vec<u64>, Vec<u64>) {
        let w = count.clamp(1, 512);
        // Measured on this deployment: the lane-parallel walk wins at 512
        // rounds (n29-sized cold batches: median ~2x the serial walk) but
        // loses at 128 rounds (n23-sized: spawn + partition overhead is not
        // amortised; interleaved warm medians 1 win / 3 losses). Require at
        // least 256 full rounds before spawning threads.
        if count / w < 256 {
            return self.generate_target_batch_serial(base_point, start_scalar, count);
        }
        let (mut wa, mut wx, mut wy, mut w_inf) =
            self.init_walk_window(base_point, start_scalar, count, w);
        let step_pt = self.g_odd;
        let (sx, sy) = match step_pt {
            Point::Affine { x, y } => (x, y),
            Point::Inf => unreachable!(),
        };
        if let Some(out) =
            self.walk_parallel(&mut wa, &mut wx, &mut wy, &mut w_inf, w, count, sx, sy, step_pt)
        {
            return out;
        }
        // A skip occurred (x = 0 or Infinity state at a cell; expected rate
        // ~2^-28 per lane-round). Re-run the exact serial generation from
        // scratch.
        self.generate_target_batch_serial(base_point, start_scalar, count)
    }

    /// H-chain lane initialisation shared by both walks: lane `i` starts at
    /// `base_point + [start_scalar + stride*i]G_odd`.
    fn init_walk_window(
        &self,
        base_point: Point,
        start_scalar: u64,
        count: usize,
        w: usize,
    ) -> (Vec<u64>, Vec<u64>, Vec<u64>, Vec<bool>) {
        let mut wx = Vec::with_capacity(w);
        let mut wy = Vec::with_capacity(w);
        let mut wa = Vec::with_capacity(w);
        let mut w_inf = Vec::with_capacity(w);

        let stride = (count.div_ceil(w) as u64).max(1);
        assert!(
            stride < self.odd_order,
            "stride must stay below the odd order for the chain init"
        );

        // Lane i must sit at `base_point + [start_scalar + stride*i]G_odd`.
        // Writing H = [stride]G_odd and P0 = base_point + [start_scalar]G_odd,
        // lane i is exactly `P0 + [i]H`, so one serial chain with a per-step
        // inversion replaces w independent scalar_muls (~37 field mults per
        // step instead of ~1200). The emitted points -- and therefore the
        // target window and every recorded scalar -- are bit-identical to the
        // scalar_mul formulation.
        let h = self.scalar_mul(self.g_odd, stride);
        let mut cur = self.add(base_point, self.scalar_mul(self.g_odd, start_scalar));
        for lane in 0..w {
            let a = (start_scalar + (lane as u64) * stride) % self.odd_order;
            wa.push(a);
            match cur {
                Point::Inf => {
                    wx.push(0);
                    wy.push(0);
                    w_inf.push(true);
                }
                Point::Affine { x, y } => {
                    wx.push(x);
                    wy.push(y);
                    w_inf.push(false);
                }
            }
            if lane + 1 < w {
                cur = self.add(cur, h);
            }
        }

        (wa, wx, wy, w_inf)
    }

    fn generate_target_batch_serial(
        &self,
        base_point: Point,
        start_scalar: u64,
        count: usize,
    ) -> (Vec<u64>, Vec<u64>, Vec<u64>) {
        let w = count.clamp(1, 512);
        let (mut wa, mut wx, mut wy, mut w_inf) =
            self.init_walk_window(base_point, start_scalar, count, w);
        let step_pt = self.g_odd;
        let (sx, sy) = match step_pt {
            Point::Affine { x, y } => (x, y),
            Point::Inf => unreachable!(),
        };
        self.walk_serial(&mut wa, &mut wx, &mut wy, &mut w_inf, w, count, sx, sy, step_pt)
    }

    /// The original serial walk loop, unchanged, operating on an initialised
    /// window.
    fn walk_serial(
        &self,
        wa: &mut Vec<u64>,
        wx: &mut Vec<u64>,
        wy: &mut Vec<u64>,
        w_inf: &mut Vec<bool>,
        w: usize,
        count: usize,
        sx: u64,
        sy: u64,
        step_pt: Point,
    ) -> (Vec<u64>, Vec<u64>, Vec<u64>) {
        let mut out_a = Vec::with_capacity(count);
        let mut out_x = Vec::with_capacity(count);
        let mut out_y = Vec::with_capacity(count);

        let mut den = vec![0u64; w];
        let mut prefix = Vec::with_capacity(w);

        while out_x.len() < count {
            for lane in 0..w {
                if out_x.len() >= count {
                    break;
                }
                if !w_inf[lane] && wx[lane] != 0 {
                    out_a.push(wa[lane]);
                    out_x.push(wx[lane]);
                    out_y.push(wy[lane]);
                }
            }
            if out_x.len() >= count {
                break;
            }

            // Advance all walkers by +G_odd with one Montgomery batch inversion.
            for lane in 0..w {
                den[lane] = if !w_inf[lane] && wx[lane] != sx {
                    wx[lane] ^ sx
                } else {
                    0
                };
            }
            self.field.batch_inv(&mut den, &mut prefix);

            for lane in 0..w {
                wa[lane] = (wa[lane] + 1) % self.odd_order;
                if den[lane] != 0 {
                    let lam = self.field.mul(wy[lane] ^ sy, den[lane]);
                    let x3 = self.field.sqr(lam) ^ lam ^ wx[lane] ^ sx ^ self.a2;
                    let y3 = self.field.mul(lam, wx[lane] ^ x3) ^ x3 ^ wy[lane];
                    wx[lane] = x3;
                    wy[lane] = y3;
                } else {
                    let cur = if w_inf[lane] {
                        Point::Inf
                    } else {
                        Point::Affine {
                            x: wx[lane],
                            y: wy[lane],
                        }
                    };
                    match self.add(cur, step_pt) {
                        Point::Inf => {
                            w_inf[lane] = true;
                            wx[lane] = 0;
                            wy[lane] = 0;
                        }
                        Point::Affine { x, y } => {
                            w_inf[lane] = false;
                            wx[lane] = x;
                            wy[lane] = y;
                        }
                    }
                }
            }
        }

        (out_a, out_x, out_y)
    }

    /// Lane-parallel replacement for [`Self::walk_serial`].
    ///
    /// Thread `t` owns the contiguous lane chunk `[t*chunk, (t+1)*chunk)` and
    /// runs every round for those lanes with a chunk-local Montgomery batch
    /// inversion (bit-identical per-element inverses, unique in a field).
    ///
    /// The serial emission order is round-major/lane-minor, so when no cell
    /// is skipped the pre-advance state of cell `(r, lane)` belongs at output
    /// index `r*w + lane`, and its scalar is `(a0[lane] + r) mod odd_order`
    /// (a single conditional subtraction, since `r` is far below
    /// `odd_order`). Each thread therefore writes its emitted cells straight
    /// into the output buffers at their final positions and counts skips
    /// (Infinity or x = 0 states, which the serial walk omits from emission).
    /// The skip probability per lane-round is ~2^-28, so the skip-free fast
    /// path is taken essentially always; if any skip occurs the returned
    /// vectors are discarded and the caller falls back to the exact serial
    /// walk.
    fn walk_parallel(
        &self,
        wa: &Vec<u64>,
        wx: &mut Vec<u64>,
        wy: &mut Vec<u64>,
        w_inf: &mut Vec<bool>,
        w: usize,
        count: usize,
        sx: u64,
        sy: u64,
        step_pt: Point,
    ) -> Option<(Vec<u64>, Vec<u64>, Vec<u64>)> {
        // Measured on this deployment: 4 walk threads beat 8 and 16 by 3-5x
        // (4 threads: 3.1-4.6ms; 8: 11.7-17.7ms; 16: 9.3-59.7ms under the
        // experiments pool; same ordering under the session's 8-CPU cgroup).
        // Re-measured at load ~100 (K34 sweep, interleaved 5 reps, bit-exact
        // across caps): cap 4 med 10.1ms vs 8: 12.6, 16: 13.7, 32: 30.2 --
        // the cap still holds. More threads oversubscribe SMT siblings and
        // co-tenant load, and spawn stagger dominates at small round counts.
        let n_avail = std::thread::available_parallelism()
            .map(|n| n.get())
            .unwrap_or(4);
        let n_threads = w.min(n_avail).min(4).max(1);
        let chunk = w.div_ceil(n_threads);
        let rounds = count.div_ceil(w);

        // Every index in 0..count is written exactly once by its owning
        // thread (cells with r*w + lane < count), so the with_capacity +
        // set_len buffers are fully initialised before any post-join read;
        // a skip result discards them.
        let mut out_a = Vec::with_capacity(count);
        let mut out_x = Vec::with_capacity(count);
        let mut out_y = Vec::with_capacity(count);
        // SAFETY: the thread closures initialise every cell before the
        // vectors are read (after join); `skips != 0` discards them.
        unsafe {
            out_a.set_len(count);
            out_x.set_len(count);
            out_y.set_len(count);
        }

        let odd_order = self.odd_order;
        let a2 = self.a2;
        let field = &self.field;

        // Raw pointers are not `Send`; wrap them so thread closures capture
        // the wrapper (whole-struct capture) instead of the pointer field.
        #[derive(Clone, Copy)]
        struct SendPtr(*mut u64);
        // SAFETY: each output index is written by exactly one thread.
        unsafe impl Send for SendPtr {}
        impl SendPtr {
            fn at(&self, i: usize) -> *mut u64 {
                unsafe { self.0.add(i) }
            }
        }
        // SAFETY: cell index r*w + lane0 + i (r < rounds, i < emitted) is
        // written by the owning thread only; the slices are read after join.
        let out_a_ptr = SendPtr(out_a.as_mut_ptr());
        let out_x_ptr = SendPtr(out_x.as_mut_ptr());
        let out_y_ptr = SendPtr(out_y.as_mut_ptr());

        let mut wx_rest: &mut [u64] = wx.as_mut_slice();
        let mut wy_rest: &mut [u64] = wy.as_mut_slice();
        let mut wi_rest: &mut [bool] = w_inf.as_mut_slice();

        let skips = std::thread::scope(|s| {
            let mut handles = Vec::new();
            for t in 0..n_threads {
                let n = chunk.min(w - t * chunk);
                if n == 0 {
                    break;
                }
                let lane0 = t * chunk;
                let (wx_t, rest2) = wx_rest.split_at_mut(n);
                let (wy_t, rest3) = wy_rest.split_at_mut(n);
                let (wi_t, rest4) = wi_rest.split_at_mut(n);
                wx_rest = rest2;
                wy_rest = rest3;
                wi_rest = rest4;

                handles.push(s.spawn(move || {
                    let mut den = vec![0u64; n];
                    let mut prefix = Vec::with_capacity(n);
                    let mut skips = 0usize;
                    for r in 0..rounds {
                        // Cells of this round this thread must emit; the
                        // final round is partial when count % w != 0.
                        let emitted = (count - r * w).saturating_sub(lane0).min(n);
                        for i in 0..emitted {
                            let x = wx_t[i];
                            if wi_t[i] || x == 0 {
                                skips += 1;
                            }
                            let mut a = wa[lane0 + i] + r as u64;
                            if a >= odd_order {
                                a -= odd_order;
                            }
                            let idx = r * w + lane0 + i;
                            unsafe {
                                *out_a_ptr.at(idx) = a;
                                *out_x_ptr.at(idx) = x;
                                *out_y_ptr.at(idx) = wy_t[i];
                            }
                            den[i] = if !wi_t[i] && x != sx { x ^ sx } else { 0 };
                        }
                        // Non-emitted tail cells of the last partial round:
                        // the serial walk never looks at them again; still
                        // advance them so the loop below stays uniform.
                        for i in emitted..n {
                            den[i] = if !wi_t[i] && wx_t[i] != sx {
                                wx_t[i] ^ sx
                            } else {
                                0
                            };
                        }
                        // Chunk-local Montgomery batch inversion: identical
                        // per-element inverses as the global batch would give.
                        field.batch_inv(&mut den, &mut prefix);

                        for i in 0..n {
                            if den[i] != 0 {
                                let lam = field.mul(wy_t[i] ^ sy, den[i]);
                                let x3 = field.sqr(lam) ^ lam ^ wx_t[i] ^ sx ^ a2;
                                let y3 = field.mul(lam, wx_t[i] ^ x3) ^ x3 ^ wy_t[i];
                                wx_t[i] = x3;
                                wy_t[i] = y3;
                            } else {
                                let cur = if wi_t[i] {
                                    Point::Inf
                                } else {
                                    Point::Affine {
                                        x: wx_t[i],
                                        y: wy_t[i],
                                    }
                                };
                                match self.add(cur, step_pt) {
                                    Point::Inf => {
                                        wi_t[i] = true;
                                        wx_t[i] = 0;
                                        wy_t[i] = 0;
                                    }
                                    Point::Affine { x, y } => {
                                        wi_t[i] = false;
                                        wx_t[i] = x;
                                        wy_t[i] = y;
                                    }
                                }
                            }
                        }
                    }
                    skips
                }));
            }
            let mut total = 0usize;
            for h in handles {
                total += h.join().expect("walk thread panicked");
            }
            total
        });
        if skips != 0 {
            return None;
        }
        Some((out_a, out_x, out_y))
    }
}

fn koblitz_group_order(n: u32, a2: u64) -> u64 {
    let t: i128 = if a2 == 1 { 1 } else { -1 };
    let mut t_prev: i128 = 2;
    let mut t_curr: i128 = t;
    for _ in 2..=n {
        let next = t * t_curr - 2 * t_prev;
        t_prev = t_curr;
        t_curr = next;
    }
    let order = (1i128 << n) + 1 - t_curr;
    assert!(order > 0, "group order must be positive");
    order as u64
}

fn distinct_prime_factors(mut n: u64) -> Vec<u64> {
    let mut primes = Vec::new();
    if n.is_multiple_of(2) {
        primes.push(2);
        while n.is_multiple_of(2) {
            n /= 2;
        }
    }
    let mut d = 3u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            primes.push(d);
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d += 2;
    }
    if n > 1 {
        primes.push(n);
    }
    primes
}

fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

// ============================================================================
// 3. Geometric subspace factor base V and PDP2ht lookup tables
// ============================================================================

/// Compute parity-check vectors h such that <h, v> = 0 (mod 2) for all v in span(vecs).
fn parity_checks_of_span(vecs: &[u64], n: u32) -> Vec<u64> {
    let mut piv = [0u64; 64];
    let mut has = [false; 64];
    for &orig in vecs {
        let mut v = orig;
        for c in (0..n as usize).rev() {
            if ((v >> c) & 1) != 0 && has[c] {
                v ^= piv[c];
            }
        }
        if v == 0 {
            continue;
        }
        let h = (63 - v.leading_zeros()) as usize;
        for c in 0..n as usize {
            if has[c] && ((piv[c] >> h) & 1) != 0 {
                piv[c] ^= v;
            }
        }
        piv[h] = v;
        has[h] = true;
    }

    let mut checks = Vec::new();
    for f in 0..n as usize {
        if has[f] {
            continue;
        }
        let mut h = 1u64 << f;
        for c in 0..n as usize {
            if has[c] && ((piv[c] >> f) & 1) != 0 {
                h |= 1u64 << c;
            }
        }
        checks.push(h);
    }
    checks
}

#[derive(Clone, Debug)]
struct Pdp2htInstance {
    curve: KoblitzCurve,
    l: usize,
    basis: Vec<u64>,
    ht_sq: Vec<u64>,
    checks: Vec<u64>,
    trrow: u64,
    sqrt_b: u64,
    trmask: u64,
    ht_tab: Vec<u64>,
    syn_tab: Vec<u64>,
    /// Canonical factor-base points (x, y) with x in V \ {0}.
    fb_points: Vec<(u64, u64)>,
    /// Fast O(1) lookup from x (for prefix geometric basis V = span{1, x, ..., x^(l-1)})
    /// to index in `fb_points`, or `u32::MAX` if x does not lift to E.
    x_to_fb: Vec<u32>,
}

impl Pdp2htInstance {
    /// Build a geometric subspace V = span{1, alpha, alpha^2, ..., alpha^(l-1)} with alpha = x (2u64).
    fn build_geometric(curve: KoblitzCurve, l: usize) -> Self {
        let f = curve.field;
        let n = f.n as usize;
        assert!(l >= 2 && l < n && l <= 20, "l must be in 2..min(n, 21)");
        let nb = n.div_ceil(8);

        let mut basis = Vec::with_capacity(l);
        let mut cur = 1u64;
        for _ in 0..l {
            basis.push(cur);
            cur = f.mul(cur, 2);
        }

        let mut ht_sq = Vec::with_capacity(l);
        let mut trrow = 0u64;
        for (j, &b) in basis.iter().enumerate() {
            ht_sq.push(f.half_trace(f.sqr(b)));
            if f.trace(b) != 0 {
                trrow |= 1u64 << j;
            }
        }

        // V^(2) = span{v_i * v_j}
        let mut prods = Vec::with_capacity(l * (l + 1) / 2);
        for i in 0..l {
            for j in i..l {
                prods.push(f.mul(basis[i], basis[j]));
            }
        }
        let checks = parity_checks_of_span(&prods, f.n);

        // Byte tables for HT(z) and V-syndrome(z)
        let v_checks = parity_checks_of_span(&basis, f.n);
        let mut ht_tab = vec![0u64; nb * 256];
        let mut syn_tab = vec![0u64; nb * 256];
        for j in 0..nb {
            for b in 0..256usize {
                let z = ((b as u64) << (8 * j)) & f.mask;
                ht_tab[j * 256 + b] = if z != 0 { f.half_trace(z) } else { 0 };
                let mut syn = 0u64;
                for (r, &vc) in v_checks.iter().enumerate() {
                    if (vc & z).count_ones() % 2 == 1 {
                        syn |= 1u64 << r;
                    }
                }
                syn_tab[j * 256 + b] = syn;
            }
        }

        let mut trmask = 0u64;
        for j in 0..n {
            if f.trace(1u64 << j) != 0 {
                trmask |= 1u64 << j;
            }
        }

        // Materialize canonical factor-base points for all x in V \ {0}.
        let v_size = 1usize << l;
        let mut x_to_fb = vec![u32::MAX; v_size];
        let mut fb_points = Vec::with_capacity(v_size / 2 + 16);
        for (x, slot) in x_to_fb.iter_mut().enumerate().skip(1) {
            let x_u64 = x as u64;
            if let Some(y) = curve.lift_canonical(x_u64) {
                let idx = fb_points.len() as u32;
                fb_points.push((x_u64, y));
                *slot = idx;
            }
        }

        Self {
            curve,
            l,
            basis,
            ht_sq,
            checks,
            trrow,
            sqrt_b: 1,
            trmask,
            ht_tab,
            syn_tab,
            fb_points,
            x_to_fb,
        }
    }

    #[inline]
    fn fb_index(&self, x: u64) -> Option<usize> {
        let xi = x as usize;
        if xi < self.x_to_fb.len() {
            let idx = self.x_to_fb[xi];
            if idx != u32::MAX {
                return Some(idx as usize);
            }
        }
        None
    }
}

// ============================================================================
// 4. Shared hit record & CPU reference PDP2ht solver
// ============================================================================

#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct Pdp2htHit {
    target_idx: u32,
    eps: u32,
    u: u64,
    x1: u64,
    x2: u64,
}

#[inline]
fn apply_tab_cpu(tab: &[u64], mut z: u64) -> u64 {
    let mut r = 0u64;
    let mut j = 0usize;
    while z != 0 {
        r ^= tab[j * 256 + (z & 0xff) as usize];
        z >>= 8;
        j += 1;
    }
    r
}

struct ResidualSystem {
    d: usize,
    u0: u64,
    p0: u64,
    s0: u64,
    f: Vec<u64>,
    pk: Vec<u64>,
    sk: Vec<u64>,
}

/// Host-side F_2 projection + RREF for a single target `s_val` and branch `eps` in {0, 1}.
fn host_project(inst: &Pdp2htInstance, s_val: u64, eps: u32) -> Option<ResidualSystem> {
    let fld = inst.curve.field;
    let l = inst.l;
    let nchk = inst.checks.len();

    let inv_s = fld.inv(s_val);
    let c0 = fld.mul(inst.sqrt_b, inv_s);
    let cols: Vec<u64> = inst
        .ht_sq
        .iter()
        .take(l)
        .map(|&v| fld.mul(s_val, v))
        .collect();
    let cst = fld.mul(s_val, apply_tab_cpu(&inst.ht_tab, fld.sqr(c0)));
    let tr_rhs = ((c0 & inst.trmask).count_ones() & 1) as u8;

    let mut pm = [0u64; 64];
    let mut pr = [0u8; 64];
    let mut has = [false; 64];

    for c in 0..=nchk {
        let (mut m, mut r) = if c < nchk {
            let chk = inst.checks[c];
            let mut row = 0u64;
            for (j, &col) in cols.iter().enumerate() {
                if ((chk & col).count_ones() & 1) != 0 {
                    row |= 1u64 << j;
                }
            }
            let rhs0 = ((chk & cst).count_ones() & 1) as u8;
            let rhss = ((chk & s_val).count_ones() & 1) as u8;
            (row, rhs0 ^ if eps != 0 { rhss } else { 0 })
        } else {
            (inst.trrow, tr_rhs)
        };

        for col in 0..l {
            if has[col] && ((m >> col) & 1) != 0 {
                m ^= pm[col];
                r ^= pr[col];
            }
        }
        if m == 0 {
            if r != 0 {
                return None;
            }
            continue;
        }
        let h = (63 - m.leading_zeros()) as usize;
        for col in 0..l {
            if has[col] && ((pm[col] >> h) & 1) != 0 {
                pm[col] ^= m;
                pr[col] ^= r;
            }
        }
        pm[h] = m;
        pr[h] = r;
        has[h] = true;
    }

    let mut x_mask = 0u64;
    for col in 0..l {
        if has[col] && pr[col] != 0 {
            x_mask |= 1u64 << col;
        }
    }
    let mut u0 = 0u64;
    for (j, &b) in inst.basis.iter().enumerate().take(l) {
        if ((x_mask >> j) & 1) != 0 {
            u0 ^= b;
        }
    }

    let mut f_vec = Vec::new();
    let mut pk_vec = Vec::new();
    let mut sk_vec = Vec::new();
    for fv in 0..l {
        if has[fv] {
            continue;
        }
        let mut vec_mask = 1u64 << fv;
        for col in 0..l {
            if has[col] && ((pm[col] >> fv) & 1) != 0 {
                vec_mask |= 1u64 << col;
            }
        }
        let mut fe = 0u64;
        for (j, &b) in inst.basis.iter().enumerate().take(l) {
            if ((vec_mask >> j) & 1) != 0 {
                fe ^= b;
            }
        }
        let sk = fld.sqr(fe);
        let pk = fld.mul(s_val, apply_tab_cpu(&inst.ht_tab, sk));
        f_vec.push(fe);
        sk_vec.push(sk);
        pk_vec.push(pk);
    }

    let w = u0 ^ c0;
    let p0 = fld.mul(
        s_val,
        apply_tab_cpu(&inst.ht_tab, fld.sqr(w)) ^ u64::from(eps),
    );
    let s0 = fld.sqr(u0);

    Some(ResidualSystem {
        d: f_vec.len(),
        u0,
        p0,
        s0,
        f: f_vec,
        pk: pk_vec,
        sk: sk_vec,
    })
}

/// Exact CPU reference implementation of `PDP2ht` batch search (mirrors `htenum.c`).
fn pdp2ht_cpu_batch(inst: &Pdp2htInstance, ss: &[u64]) -> Vec<Pdp2htHit> {
    let fld = inst.curve.field;
    let mut hits = Vec::new();
    let mut us = Vec::with_capacity(256);
    let mut ps = Vec::with_capacity(256);
    let mut invs = Vec::with_capacity(256);
    let mut prefix = Vec::with_capacity(256);

    for (ti, &s_val) in ss.iter().enumerate() {
        for eps in 0..2u32 {
            let Some(sys) = host_project(inst, s_val, eps) else {
                continue;
            };
            let total = 1usize << sys.d;
            let mut u = sys.u0;
            let mut p = sys.p0;
            let mut s = sys.s0;
            let mut i = 0usize;

            while i < total {
                us.clear();
                ps.clear();
                invs.clear();
                while us.len() < 256 && i < total {
                    if i > 0 {
                        let k = i.trailing_zeros() as usize;
                        u ^= sys.f[k];
                        p ^= sys.pk[k];
                        s ^= sys.sk[k];
                    }
                    if u == 0 {
                        let x = fld.sqrt(p);
                        if x != 0 && apply_tab_cpu(&inst.syn_tab, x) == 0 {
                            hits.push(Pdp2htHit {
                                target_idx: ti as u32,
                                eps,
                                u: 0,
                                x1: x,
                                x2: x,
                            });
                        }
                    } else {
                        us.push(u);
                        ps.push(p);
                        invs.push(s);
                    }
                    i += 1;
                }
                if us.is_empty() {
                    continue;
                }
                fld.batch_inv(&mut invs, &mut prefix);
                for j in 0..us.len() {
                    let z = fld.mul(ps[j], invs[j]);
                    if ((z & inst.trmask).count_ones() & 1) != 0 {
                        continue;
                    }
                    let x = fld.mul(us[j], apply_tab_cpu(&inst.ht_tab, z));
                    if apply_tab_cpu(&inst.syn_tab, x) != 0 {
                        continue;
                    }
                    let y = x ^ us[j];
                    let (x1, x2) = if x <= y { (x, y) } else { (y, x) };
                    hits.push(Pdp2htHit {
                        target_idx: ti as u32,
                        eps,
                        u: us[j],
                        x1,
                        x2,
                    });
                }
            }
        }
    }
    hits
}

// ============================================================================
// 5. CUDA FFI + Safe RAII Wrapper (`suite/cuda/pdp2ht_kernel.cu`)
// ============================================================================

#[cfg(pdp2ht_cuda)]
mod cuda_ffi {
    use super::{Pdp2htHit, Pdp2htInstance, ResidualSystem};
    use std::ffi::{c_int, c_void, CStr};
    use std::ptr;

    const CUDA_SUCCESS: c_int = 0;
    const CUDA_MEMCPY_HOST_TO_DEVICE: c_int = 1;
    const CUDA_MEMCPY_DEVICE_TO_HOST: c_int = 2;

    /// `cudaDeviceScheduleSpin` (0x01): `cudaDeviceSynchronize` polls the
    /// completion queue instead of yielding the thread, so the wake-up latency
    /// is not at the mercy of the OS scheduler (the co-tenant replay load made
    /// the yield-based floor ~2ms per round). Must be called before the
    /// primary context exists; later calls return `cudaErrorSetOnActiveProcess`
    /// and are ignored.
    const CUDA_DEVICE_SCHEDULE_SPIN: c_int = 0x01;

    extern "C" {
        fn cudaMalloc(dev_ptr: *mut *mut c_void, size: usize) -> c_int;
        fn cudaFree(dev_ptr: *mut c_void) -> c_int;
        fn cudaMemcpy(dst: *mut c_void, src: *const c_void, count: usize, kind: c_int) -> c_int;
        fn cudaMemset(dev_ptr: *mut c_void, value: c_int, count: usize) -> c_int;
        fn cudaDeviceSynchronize() -> c_int;
        fn cudaSetDeviceFlags(flags: c_int) -> c_int;
        fn cudaGetErrorString(error: c_int) -> *const std::ffi::c_char;

        fn pdp2ht_launch_batch(
            n: c_int,
            mod_full: u64,
            l: c_int,
            d_basis: *const u64,
            d_ht_sq: *const u64,
            d_checks: *const u64,
            nchk: c_int,
            trrow: u64,
            sqrt_b: u64,
            d_ht_tab: *const c_void,
            d_syn_tab: *const c_void,
            trmask: u64,
            d_ss: *const u64,
            count: c_int,
            d_inv_S: *mut u64,
            d_hits_count: *mut u32,
            d_cand_count: *mut u64,
            d_nhits: *mut u32,
            d_hits: *mut Pdp2htHit,
            max_hits: u32,
            grid_blocks: c_int,
            stream: *mut c_void,
        ) -> c_int;

        fn pdp2ht_launch_single_enum(
            n: c_int,
            mod_full: u64,
            d: c_int,
            u0: u64,
            p0: u64,
            s0: u64,
            d_f: *const u64,
            d_pk: *const u64,
            d_sk: *const u64,
            d_ht_tab: *const c_void,
            d_syn_tab: *const c_void,
            trmask: u64,
            target_idx: u32,
            eps: u32,
            d_nhits: *mut u32,
            d_hits: *mut Pdp2htHit,
            max_hits: u32,
            max_p: c_int,
            stream: *mut c_void,
        ) -> c_int;
    }

    fn cuda_check(code: c_int, ctx: &str) -> Result<(), String> {
        if code == CUDA_SUCCESS {
            return Ok(());
        }
        // SAFETY: cudaGetErrorString always returns a valid static NUL-terminated string.
        let msg = unsafe { CStr::from_ptr(cudaGetErrorString(code)) }
            .to_string_lossy()
            .into_owned();
        Err(format!("CUDA error in {ctx}: {msg} (code {code})"))
    }

    /// Ask the driver to spin-wait device synchronization. Best-effort: if the
    /// primary context already exists the flag call fails with
    /// `cudaErrorSetOnActiveProcess` (0x1f) and the default scheduling stays.
    pub fn set_spin_device_sync() {
        // SAFETY: cudaSetDeviceFlags takes only a bit-flag argument.
        let _ = unsafe { cudaSetDeviceFlags(CUDA_DEVICE_SCHEDULE_SPIN) };
    }

    struct DeviceBuf<T> {
        ptr: *mut T,
        len: usize,
    }

    impl<T> DeviceBuf<T> {
        fn alloc(len: usize) -> Result<Self, String> {
            let alloc_len = len.max(1);
            let bytes = alloc_len * std::mem::size_of::<T>();
            let mut raw: *mut c_void = ptr::null_mut();
            // SAFETY: raw is a valid out-pointer for cudaMalloc.
            let err = unsafe { cudaMalloc(&mut raw, bytes) };
            cuda_check(err, "cudaMalloc")?;
            Ok(Self {
                ptr: raw.cast::<T>(),
                len: alloc_len,
            })
        }

        fn from_slice(src: &[T]) -> Result<Self, String> {
            let mut buf = Self::alloc(src.len())?;
            if !src.is_empty() {
                buf.copy_from_host(src)?;
            }
            Ok(buf)
        }

        fn copy_from_host(&mut self, src: &[T]) -> Result<(), String> {
            assert!(src.len() <= self.len, "DeviceBuf::copy_from_host overflow");
            if src.is_empty() {
                return Ok(());
            }
            let bytes = std::mem::size_of_val(src);
            // SAFETY: self.ptr has capacity >= src.len() elements.
            let err = unsafe {
                cudaMemcpy(
                    self.ptr.cast::<c_void>(),
                    src.as_ptr().cast::<c_void>(),
                    bytes,
                    CUDA_MEMCPY_HOST_TO_DEVICE,
                )
            };
            cuda_check(err, "cudaMemcpy H2D")
        }

        fn copy_to_host(&self, dst: &mut [T]) -> Result<(), String> {
            assert!(dst.len() <= self.len, "DeviceBuf::copy_to_host overflow");
            if dst.is_empty() {
                return Ok(());
            }
            let bytes = std::mem::size_of_val(dst);
            // SAFETY: dst has valid writable memory of `bytes` bytes.
            let err = unsafe {
                cudaMemcpy(
                    dst.as_mut_ptr().cast::<c_void>(),
                    self.ptr.cast::<c_void>(),
                    bytes,
                    CUDA_MEMCPY_DEVICE_TO_HOST,
                )
            };
            cuda_check(err, "cudaMemcpy D2H")
        }

        fn zero(&mut self) -> Result<(), String> {
            let bytes = self.len * std::mem::size_of::<T>();
            // SAFETY: self.ptr is a valid device allocation of `bytes` bytes.
            let err = unsafe { cudaMemset(self.ptr.cast::<c_void>(), 0, bytes) };
            cuda_check(err, "cudaMemset")
        }
    }

    impl<T> Drop for DeviceBuf<T> {
        fn drop(&mut self) {
            if !self.ptr.is_null() {
                // SAFETY: self.ptr was allocated by cudaMalloc and is freed once.
                unsafe {
                    let _ = cudaFree(self.ptr.cast::<c_void>());
                }
                self.ptr = ptr::null_mut();
            }
        }
    }

    pub struct Pdp2htGpuContext {
        n: i32,
        mod_full: u64,
        l: i32,
        nchk: i32,
        trrow: u64,
        sqrt_b: u64,
        trmask: u64,
        d_basis: DeviceBuf<u64>,
        d_ht_sq: DeviceBuf<u64>,
        d_checks: DeviceBuf<u64>,
        d_ht_tab: DeviceBuf<u8>,
        d_syn_tab: DeviceBuf<u8>,
        d_ss: DeviceBuf<u64>,
        d_inv_S: DeviceBuf<u64>,
        d_nhits: DeviceBuf<u32>,
        d_hits: DeviceBuf<Pdp2htHit>,
        max_hits: u32,
    }

    impl Pdp2htGpuContext {
        pub fn new(inst: &Pdp2htInstance, max_batch: usize, max_hits: u32) -> Result<Self, String> {
            // Request spin-based device synchronization before the first
            // allocation creates the primary context (see set_spin_device_sync).
            set_spin_device_sync();
            // K31: for n <= 32 every LUT entry is a reduced field element
            // < 2^n <= 2^32, so the device tables are uploaded as uint32
            // (the kernel's SMALL_N path reads them as uint32); wider fields
            // keep uint64. The CPU oracle keeps u64 tables regardless.
            let tab_u32 = inst.curve.field.n <= 32;
            let tab_bytes = |tab: &[u64]| -> Result<Vec<u8>, String> {
                let mut v = Vec::with_capacity(tab.len() * if tab_u32 { 4 } else { 8 });
                for &x in tab {
                    if tab_u32 {
                        assert!(x >> 32 == 0, "K31: table entry does not fit in 32 bits");
                        v.extend_from_slice(&(x as u32).to_le_bytes());
                    } else {
                        v.extend_from_slice(&x.to_le_bytes());
                    }
                }
                Ok(v)
            };
            Ok(Self {
                n: inst.curve.field.n as i32,
                mod_full: inst.curve.field.mod_full,
                l: inst.l as i32,
                nchk: inst.checks.len() as i32,
                trrow: inst.trrow,
                sqrt_b: inst.sqrt_b,
                trmask: inst.trmask,
                d_basis: DeviceBuf::from_slice(&inst.basis)?,
                d_ht_sq: DeviceBuf::from_slice(&inst.ht_sq)?,
                d_checks: DeviceBuf::from_slice(&inst.checks)?,
                d_ht_tab: DeviceBuf::from_slice(&tab_bytes(&inst.ht_tab)?)?,
                d_syn_tab: DeviceBuf::from_slice(&tab_bytes(&inst.syn_tab)?)?,
                d_ss: DeviceBuf::alloc(max_batch)?,
                d_inv_S: DeviceBuf::alloc(max_batch)?,
                d_nhits: DeviceBuf::alloc(1)?,
                d_hits: DeviceBuf::alloc(max_hits as usize)?,
                max_hits,
            })
        }

        pub fn search_batch(&mut self, ss: &[u64]) -> Result<Vec<Pdp2htHit>, String> {
            if ss.is_empty() {
                return Ok(Vec::new());
            }
            let trace = std::env::var_os("PDP2HT_TRACE").is_some();
            let t0 = std::time::Instant::now();
            if ss.len() > self.d_ss.len {
                self.d_ss = DeviceBuf::alloc(ss.len())?;
            }
            /* K32: the inv_S pre-pass buffer tracks d_ss's capacity. */
            if ss.len() > self.d_inv_S.len {
                self.d_inv_S = DeviceBuf::alloc(ss.len())?;
            }
            self.d_ss.copy_from_host(ss)?;
            let t1 = std::time::Instant::now();
            self.d_nhits.zero()?;

            // SAFETY: all device buffers are valid allocations matching the kernel signature.
            let err = unsafe {
                pdp2ht_launch_batch(
                    self.n,
                    self.mod_full,
                    self.l,
                    self.d_basis.ptr,
                    self.d_ht_sq.ptr,
                    self.d_checks.ptr,
                    self.nchk,
                    self.trrow,
                    self.sqrt_b,
                    self.d_ht_tab.ptr.cast::<c_void>(),
                    self.d_syn_tab.ptr.cast::<c_void>(),
                    self.trmask,
                    self.d_ss.ptr,
                    ss.len() as c_int,
                    self.d_inv_S.ptr,
                    ptr::null_mut(),
                    ptr::null_mut(),
                    self.d_nhits.ptr,
                    self.d_hits.ptr,
                    self.max_hits,
                    0,
                    ptr::null_mut(),
                )
            };
            cuda_check(err, "pdp2ht_launch_batch")?;
            let t2 = std::time::Instant::now();
            // SAFETY: synchronize default stream after kernel launch.
            cuda_check(unsafe { cudaDeviceSynchronize() }, "cudaDeviceSynchronize")?;
            let t3 = std::time::Instant::now();

            let mut nhits_host = [0u32; 1];
            self.d_nhits.copy_to_host(&mut nhits_host)?;
            let count = (nhits_host[0].min(self.max_hits)) as usize;
            let mut hits = vec![Pdp2htHit::default(); count];
            self.d_hits.copy_to_host(&mut hits)?;
            if trace {
                let t4 = std::time::Instant::now();
                eprintln!(
                    "[pdp2ht-trace] n={} ss={} memcpy_in={:.3} launch={:.3} sync={:.3} hits={} hits_copy={:.3}",
                    self.n,
                    ss.len(),
                    (t1 - t0).as_secs_f64() * 1e3,
                    (t2 - t1).as_secs_f64() * 1e3,
                    (t3 - t2).as_secs_f64() * 1e3,
                    hits.len(),
                    (t4 - t3).as_secs_f64() * 1e3,
                );
            }
            Ok(hits)
        }

        pub fn search_single_enum(
            &mut self,
            sys: &ResidualSystem,
            target_idx: u32,
            eps: u32,
        ) -> Result<Vec<Pdp2htHit>, String> {
            let d_f = DeviceBuf::from_slice(&sys.f)?;
            let d_pk = DeviceBuf::from_slice(&sys.pk)?;
            let d_sk = DeviceBuf::from_slice(&sys.sk)?;
            self.d_nhits.zero()?;

            // SAFETY: all device buffers are valid allocations matching the kernel signature.
            let err = unsafe {
                pdp2ht_launch_single_enum(
                    self.n,
                    self.mod_full,
                    sys.d as c_int,
                    sys.u0,
                    sys.p0,
                    sys.s0,
                    d_f.ptr,
                    d_pk.ptr,
                    d_sk.ptr,
                    self.d_ht_tab.ptr.cast::<c_void>(),
                    self.d_syn_tab.ptr.cast::<c_void>(),
                    self.trmask,
                    target_idx,
                    eps,
                    self.d_nhits.ptr,
                    self.d_hits.ptr,
                    self.max_hits,
                    0,
                    ptr::null_mut(),
                )
            };
            cuda_check(err, "pdp2ht_launch_single_enum")?;
            // SAFETY: synchronize default stream after kernel launch.
            cuda_check(unsafe { cudaDeviceSynchronize() }, "cudaDeviceSynchronize")?;

            let mut nhits_host = [0u32; 1];
            self.d_nhits.copy_to_host(&mut nhits_host)?;
            let count = (nhits_host[0].min(self.max_hits)) as usize;
            let mut hits = vec![Pdp2htHit::default(); count];
            self.d_hits.copy_to_host(&mut hits)?;
            Ok(hits)
        }
    }
}

// ============================================================================
// 6. Sparse Gaussian elimination mod prime r (exact for 2-sparse relation matrices)
// ============================================================================

#[inline]
fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    // K35: u128 addition is two instructions; the u128 modulo was the cost.
    // When the sum fits in u64 (the common case for reduced inputs), take
    // the hardware u64 division instead.
    if s >> 64 == 0 {
        (s as u64) % m
    } else {
        (s % u128::from(m)) as u64
    }
}

#[inline]
fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    let p = u128::from(a) * u128::from(b);
    // K35: u128 multiply is two instructions (mulx); the u128 modulo was a
    // software division. When the product fits in u64 -- guaranteed for
    // reduced inputs with m < 2^32 -- take the hardware u64 division.
    if p >> 64 == 0 {
        (p as u64) % m
    } else {
        (p % u128::from(m)) as u64
    }
}

fn inv_mod(a: u64, m: u64) -> u64 {
    assert!(a > 0 && a < m, "inv_mod requires 0 < a < m");
    // K35: for m < 2^31 the Bezout coefficients are bounded by m/2 and the
    // quotient products by 2^62, so the extended-Euclid recurrence runs in
    // i64 with hardware division instead of i128 software division. Same
    // recurrence, bit-identical result.
    if m < (1i64 << 31) as u64 {
        let mut t: i64 = 0;
        let mut new_t: i64 = 1;
        let mut r: i64 = m as i64;
        let mut new_r: i64 = a as i64;
        while new_r != 0 {
            let q = r / new_r;
            let tmp_t = t - q * new_t;
            t = new_t;
            new_t = tmp_t;
            let tmp_r = r - q * new_r;
            r = new_r;
            new_r = tmp_r;
        }
        assert_eq!(r, 1, "element not invertible mod m");
        if t < 0 {
            t += m as i64;
        }
        return t as u64;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(m);
    let mut new_r: i128 = i128::from(a);
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    assert_eq!(r, 1, "element not invertible mod m");
    if t < 0 {
        t += i128::from(m);
    }
    t as u64
}

type PivotRow = (Vec<(usize, u64)>, u64);

/// Incremental sparse Gaussian elimination mod prime `r`.
/// For 2-sparse relation matrices, every reduced pivot row remains weight <= 2 (zero fill-in).
struct SparseModSolver {
    r: u64,
    num_vars: usize,
    /// `pivots[lead_col] = Some((other_terms, rhs))` representing
    /// `1 * u[lead_col] + sum_{c, k} k * u[c] == rhs (mod r)` with all `c > lead_col`.
    pivots: Vec<Option<PivotRow>>,
    rank: usize,
    relations_accepted: usize,
    /// K35: reusable merge buffer for the reduce branch of
    /// `insert_relation`. The merged row is swapped with the live row, so
    /// steady-state inserts allocate nothing.
    scratch: Vec<(usize, u64)>,
}

impl SparseModSolver {
    fn new(num_vars: usize, r: u64) -> Self {
        Self {
            r,
            num_vars,
            pivots: vec![None; num_vars],
            rank: 0,
            relations_accepted: 0,
            scratch: Vec::new(),
        }
    }

    fn insert_relation(&mut self, mut terms: Vec<(usize, u64)>, mut rhs: u64) -> bool {
        let r = self.r;
        rhs %= r;
        canonicalize_terms(&mut terms, r);

        while !terms.is_empty() {
            let (lead_col, lead_coeff) = terms[0];
            if let Some((piv_tail, piv_rhs)) = &self.pivots[lead_col] {
                // Subtract lead_coeff * pivot_row from current row. The
                // remaining original terms stay sorted with distinct
                // columns and the negated pivot tail is sorted too, so one
                // linear merge replaces the full re-canonicalization (K35).
                // Pivot rows stay weight <= 2 (zero fill-in), so the merge
                // is tiny. The merged row lands in `self.scratch` (taken
                // out first; disjoint field borrows) and is swapped with
                // `terms`, so steady-state inserts allocate nothing -- the
                // per-step pivot-tail clone and the full re-sort are gone.
                let piv_rhs_val = *piv_rhs;
                terms.remove(0);
                let mut scratch = std::mem::take(&mut self.scratch);
                scratch.clear();
                let mut i = 0usize;
                let mut j = 0usize;
                let n = terms.len();
                let m = piv_tail.len();
                while i < n || j < m {
                    let (c, coeff) = if j >= m || (i < n && terms[i].0 <= piv_tail[j].0) {
                        let v = terms[i];
                        i += 1;
                        v
                    } else {
                        let sub = mul_mod(lead_coeff, piv_tail[j].1, r);
                        j += 1;
                        (piv_tail[j - 1].0, if sub == 0 { 0 } else { r - sub })
                    };
                    // Fold equal columns from both runs.
                    let mut coeff = coeff;
                    while i < n && terms[i].0 == c {
                        coeff = add_mod(coeff, terms[i].1, r);
                        i += 1;
                    }
                    while j < m && piv_tail[j].0 == c {
                        let sub = mul_mod(lead_coeff, piv_tail[j].1, r);
                        j += 1;
                        coeff = add_mod(coeff, if sub == 0 { 0 } else { r - sub }, r);
                    }
                    if coeff != 0 {
                        scratch.push((c, coeff));
                    }
                }
                rhs = sub_mod(rhs, mul_mod(lead_coeff, piv_rhs_val, r), r);
                std::mem::swap(&mut terms, &mut scratch);
                self.scratch = scratch;
            } else {
                let inv = inv_mod(lead_coeff, r);
                let mut tail = Vec::with_capacity(terms.len() - 1);
                for &(c, k) in &terms[1..] {
                    tail.push((c, mul_mod(k, inv, r)));
                }
                let norm_rhs = mul_mod(rhs, inv, r);
                self.pivots[lead_col] = Some((tail, norm_rhs));
                self.rank += 1;
                self.relations_accepted += 1;
                return true;
            }
        }

        // Dependent row: verify consistency (rhs must be 0 mod r).
        assert_eq!(rhs, 0, "inconsistent relation detected mod r={r}");
        self.relations_accepted += 1;
        false
    }

    /// Back-substitute from highest index down to 0, returning `Option<u64>` for each variable.
    fn solve(&self) -> Vec<Option<u64>> {
        let r = self.r;
        let mut sol: Vec<Option<u64>> = vec![None; self.num_vars];
        for col in (0..self.num_vars).rev() {
            let Some((tail, rhs)) = &self.pivots[col] else {
                continue;
            };
            let mut val = *rhs;
            let mut ok = true;
            for &(other_col, coeff) in tail {
                if let Some(other_val) = sol[other_col] {
                    val = sub_mod(val, mul_mod(coeff, other_val, r), r);
                } else {
                    ok = false;
                    break;
                }
            }
            if ok {
                sol[col] = Some(val);
            }
        }
        sol
    }
}

fn canonicalize_terms(terms: &mut Vec<(usize, u64)>, r: u64) {
    // K35: relation rows are weight-2 on entry and shrink/grow by the pivot
    // tail width, so the common case is a handful of terms -- insertion
    // sort beats the generic sort's call overhead there.
    if terms.len() > 1 && terms.len() <= 8 {
        for i in 1..terms.len() {
            let mut j = i;
            while j > 0 && terms[j - 1].0 > terms[j].0 {
                terms.swap(j - 1, j);
                j -= 1;
            }
        }
    } else {
        terms.sort_unstable_by_key(|&(c, _)| c);
    }
    let mut write = 0usize;
    let mut i = 0usize;
    while i < terms.len() {
        let col = terms[i].0;
        let mut coeff = terms[i].1 % r;
        i += 1;
        while i < terms.len() && terms[i].0 == col {
            coeff = add_mod(coeff, terms[i].1 % r, r);
            i += 1;
        }
        if coeff != 0 {
            terms[write] = (col, coeff);
            write += 1;
        }
    }
    terms.truncate(write);
}

// ============================================================================
// 7. Sign resolution and end-to-end index calculus + coordinate-only descent
// ============================================================================

/// Given a `Pdp2htHit` for target point `target = (tx, ty)`, resolve `(i1, s1, i2, s2)`
/// such that `s1 * P[i1] + s2 * P[i2] == target` on `E_a`.
/// Returns `None` if `x1` or `x2` lies on the quadratic twist (not in the factor base).
///
/// Fast path: the four sign combinations of the reference iteration order are
///   s  = P1 + P2        -> (i1, +1, i2, +1)
///   d  = P1 - P2        -> (i1, +1, i2, -1)
///   -d = -P1 + P2       -> (i1, -1, i2, +1)
///   -s = -P1 - P2       -> (i1, -1, i2, -1)
/// (neg is a homomorphism: neg(P1) + P2 = -(P1 - P2), etc.) Both s and d use
/// the denominator x1 ^ x2, because neg(P2) = (x2, x2 ^ y2) keeps the same
/// x-coordinate: one field inversion serves both. d is computed only if s
/// fails (lazy), so a case-1 hit costs one inversion + one add instead of
/// the reference's up to four. All arithmetic is exact in GF(2^n), so the
/// results are bit-identical to the reference path; the checks are applied
/// in the same order, so ties (e.g. x2 = 0, where s = d) resolve identically.
fn resolve_hit_relation(
    inst: &Pdp2htInstance,
    hit: Pdp2htHit,
    tx: u64,
    ty: u64,
) -> Option<(usize, i8, usize, i8)> {
    let i1 = inst.fb_index(hit.x1)?;
    let i2 = inst.fb_index(hit.x2)?;
    let (x1, y1) = inst.fb_points[i1];
    let (x2, y2) = inst.fb_points[i2];

    if i1 == i2 {
        let p1 = Point::Affine { x: x1, y: y1 };
        let target = Point::Affine { x: tx, y: ty };
        let d = inst.curve.double(p1);
        if d == target {
            return Some((i1, 1, i2, 1));
        }
        if inst.curve.neg(d) == target {
            return Some((i1, -1, i2, -1));
        }
        return None;
    }

    // The four sign combinations, in the reference iteration order, are
    //   s  = P1 + P2        -> (i1, +1, i2, +1)
    //   d  = P1 - P2        -> (i1, +1, i2, -1)
    //   -d = -P1 + P2       -> (i1, -1, i2, +1)
    //   -s = -P1 - P2       -> (i1, -1, i2, -1)
    // (neg is a homomorphism: neg(P1) + P2 = -(P1 - P2), etc.) Both s and d
    // use the denominator x1 ^ x2, because neg(P2) = (x2, x2 ^ y2) keeps the
    // same x-coordinate: one field inversion serves both. d is computed only
    // if s fails (lazy), so a case-1 hit still costs one inversion + one add.
    // All arithmetic is exact in GF(2^n), so the results are bit-identical to
    // the reference path.
    let field = &inst.curve.field;
    let a2 = inst.curve.a2;
    let den = x1 ^ x2;
    if den == 0 {
        // Cannot happen for distinct FB indices (x_to_fb is injective on x),
        // but fall back to the general point-op path for safety.
        let p1 = Point::Affine { x: x1, y: y1 };
        let p2 = Point::Affine { x: x2, y: y2 };
        let target = Point::Affine { x: tx, y: ty };
        let neg_p1 = inst.curve.neg(p1);
        let neg_p2 = inst.curve.neg(p2);
        for (a_pt, s1) in [(p1, 1i8), (neg_p1, -1i8)] {
            for (b_pt, s2) in [(p2, 1i8), (neg_p2, -1i8)] {
                if inst.curve.add(a_pt, b_pt) == target {
                    return Some((i1, s1, i2, s2));
                }
            }
        }
        return None;
    }
    let inv = field.inv(den);
    resolve_relation_with_inv(field, a2, i1, i2, x1, y1, x2, y2, tx, ty, inv)
}

/// Relation resolution after the slope denominator's inverse is known:
/// the four sign combinations in reference iteration order. Shared by
/// `resolve_hit_relation` (per-hit inverse) and
/// `resolve_hit_relations_batched` (batched inverse) so the check logic
/// and order are literally one copy. `inv` is the inverse of `x1 ^ x2`.
#[inline]
fn resolve_relation_with_inv(
    field: &Gf2n,
    a2: u64,
    i1: usize,
    i2: usize,
    x1: u64,
    y1: u64,
    x2: u64,
    y2: u64,
    tx: u64,
    ty: u64,
    inv: u64,
) -> Option<(usize, i8, usize, i8)> {
    // s = add(p1, p2), inlined from the affine branch of `add`.
    let lam_s = field.mul(y1 ^ y2, inv);
    let xs = field.sqr(lam_s) ^ lam_s ^ x1 ^ x2 ^ a2;
    let ys = field.mul(lam_s, x1 ^ xs) ^ xs ^ y1;
    if xs == tx && ys == ty {
        return Some((i1, 1, i2, 1));
    }
    // d = add(p1, neg_p2); the slope numerator is y1 ^ (x2 ^ y2).
    let lam_d = field.mul(y1 ^ x2 ^ y2, inv);
    let xd = field.sqr(lam_d) ^ lam_d ^ x1 ^ x2 ^ a2;
    let yd = field.mul(lam_d, x1 ^ xd) ^ xd ^ y1;
    if xd == tx && yd == ty {
        return Some((i1, 1, i2, -1));
    }
    // -d = (xd, xd ^ yd); -s = (xs, xs ^ ys).
    if xd == tx && (xd ^ yd) == ty {
        return Some((i1, -1, i2, 1));
    }
    if xs == tx && (xs ^ ys) == ty {
        return Some((i1, -1, i2, -1));
    }
    None
}

/// K22: resolve a batch of hits with one Montgomery batch inversion of the
/// slope denominators instead of one full field inversion per hit (the
/// per-hit `field.inv` measured 45% of the resolve cost at n29). Each
/// hit's resolution is a pure function of its own data, so resolving the
/// batched subset and consuming the results in hit order produces the
/// identical relation sequence as the per-hit path; `batch_inv` is
/// bit-identical to per-element `field.inv` (the field inverse is unique in
/// GF(2^n); guarded by `batch_inv_matches_per_element_reference`). Hits that
/// are not clean case-2 hits — missing FB entries, i1 == i2 (doubling
/// check), or a zero slope denominator — fall back to `resolve_hit_relation`
/// so every hit takes the same code path it would have taken serially.
fn resolve_hit_relations_batched(
    inst: &Pdp2htInstance,
    hits: &[Pdp2htHit],
    xs: &[u64],
    ys: &[u64],
) -> Vec<Option<(usize, i8, usize, i8)>> {
    let field = &inst.curve.field;
    let mut results: Vec<Option<(usize, i8, usize, i8)>> = vec![None; hits.len()];

    // Classify: only hits with two distinct, present FB indices and a
    // nonzero slope denominator join the inversion batch; everything else
    // resolves through the per-hit path immediately.
    let mut batch: Vec<(usize, usize, usize)> = Vec::with_capacity(hits.len()); // (slot, i1, i2)
    let mut dens: Vec<u64> = Vec::with_capacity(hits.len());
    for (k, hit) in hits.iter().enumerate() {
        let ti = hit.target_idx as usize;
        let (i1, i2) = (inst.fb_index(hit.x1), inst.fb_index(hit.x2));
        match (i1, i2) {
            (Some(i1), Some(i2)) if i1 != i2 => {
                let (x1, _) = inst.fb_points[i1];
                let (x2, _) = inst.fb_points[i2];
                let den = x1 ^ x2;
                if den != 0 {
                    batch.push((k, i1, i2));
                    dens.push(den);
                } else {
                    results[k] = resolve_hit_relation(inst, *hit, xs[ti], ys[ti]);
                }
            }
            // fb_index miss (resolve_hit_relation's `?` yields None) or the
            // i1 == i2 doubling check: keep the per-hit path.
            _ => results[k] = resolve_hit_relation(inst, *hit, xs[ti], ys[ti]),
        }
    }

    if !dens.is_empty() {
        let mut prefix = Vec::new();
        field.batch_inv(&mut dens, &mut prefix);
    }
    for (entry, &inv) in batch.iter().zip(dens.iter()) {
        let (k, i1, i2) = *entry;
        let hit = hits[k];
        let (x1, y1) = inst.fb_points[i1];
        let (x2, y2) = inst.fb_points[i2];
        let ti = hit.target_idx as usize;
        results[k] = resolve_relation_with_inv(
            field,
            inst.curve.a2,
            i1,
            i2,
            x1,
            y1,
            x2,
            y2,
            xs[ti],
            ys[ti],
            inv,
        );
    }
    results
}

fn sign_to_mod(s: i8, r: u64) -> u64 {
    if s > 0 {
        1
    } else {
        r - 1
    }
}

struct ColdPhaseStats {
    fb_size: usize,
    targets_tested: usize,
    raw_hits: usize,
    relations_total: usize,
    rank: usize,
    solved_vars: usize,
    target_gen_ms: f64,
    pdp_ms: f64,
    linalg_ms: f64,
    total_ms: f64,
}

struct OnlinePhaseStats {
    attempts: usize,
    recovered_k: u64,
    total_ms: f64,
}

/// K27: pre-spawned pipelined cold target generator.
///
/// `generate_target_batch` depends only on the curve and the round index
/// (`next_scalar` is a deterministic function of the round), never on the
/// geometric instance (basis, hash tables) or the GPU context. The
/// producer can therefore start generating cold round 0 BEFORE the
/// instance and context are built, hiding the first round's generation
/// (~8ms under co-tenant load) under the ~9ms of setup work instead of
/// exposing it at the head of the cold phase.
///
/// The thread is DETACHED (std::thread::spawn, never joined): it owns the
/// curve clone and both channel endpoints, and exits on its own once the
/// consumer drops `tx_start` (a parked `rx_start.recv()` fails) or sets
/// `stop`. Dropping the whole `ColdProducer` closes `rx`, which also ends
/// it at the next send.
struct ColdProducer {
    rx: mpsc::Receiver<(Vec<u64>, Vec<u64>, Vec<u64>, f64)>,
    tx_start: mpsc::Sender<()>,
    stop: Arc<AtomicBool>,
}

/// K21/K27 producer thread body: paced generation (round 0 unconditionally,
/// round r+1 only after the consumer releases it at round r's GPU launch),
/// stop-flag exit. Same arithmetic and target sequence as the inline
/// producer this replaces.
fn spawn_cold_producer(curve: &KoblitzCurve, batch_size: usize) -> ColdProducer {
    let odd_order = curve.odd_order;
    let stop = Arc::new(AtomicBool::new(false));
    let (tx, rx) = mpsc::channel();
    let (tx_start, rx_start) = mpsc::channel::<()>();
    let stop_p = stop.clone();
    let curve_c = curve.clone();
    std::thread::spawn(move || {
        let mut next_scalar = 1u64;
        for round in 0..64 {
            if round > 0 && rx_start.recv().is_err() {
                break;
            }
            if stop_p.load(Ordering::Relaxed) {
                break;
            }
            let t = Instant::now();
            let (scalars, xs, ys) =
                curve_c.generate_target_batch(Point::Inf, next_scalar, batch_size);
            let ms = t.elapsed().as_secs_f64() * 1e3;
            next_scalar = (next_scalar + (batch_size as u64) * 3 + 17) % odd_order;
            if next_scalar == 0 {
                next_scalar = 1;
            }
            if tx.send((scalars, xs, ys, ms)).is_err() {
                break;
            }
        }
    });
    ColdProducer {
        rx,
        tx_start,
        stop,
    }
}

/// Mutable accumulators the pipelined cold consumer updates per round.
struct ColdAccum {
    targets_tested: usize,
    raw_hits: usize,
    target_gen_ms: f64,
    pdp_ms: f64,
    linalg_ms: f64,
    solver: SparseModSolver,
    solution: Vec<Option<u64>>,
    solved_vars: usize,
}

/// K21 pipelined consumer: one round per received batch — GPU phase, then
/// relation insertion + sparse solve, then the 98% gate. Shared by the
/// inline (scoped) and pre-spawned (K27) producer paths so both consume
/// identically.
fn consume_cold_rounds<F>(
    inst: &Pdp2htInstance,
    min_solved: usize,
    mut batch_oracle: F,
    rx: &mpsc::Receiver<(Vec<u64>, Vec<u64>, Vec<u64>, f64)>,
    tx_start: &mpsc::Sender<()>,
    acc: &mut ColdAccum,
) where
    F: FnMut(&[u64]) -> Vec<Pdp2htHit>,
{
    let r = inst.curve.r;
    for round_idx in 0..64 {
        let (scalars, xs, ys, gen_ms) =
            rx.recv().expect("target-generation producer failed");
        acc.target_gen_ms += gen_ms;
        acc.targets_tested += xs.len();

        // Release the producer for the next round so its generation
        // overlaps this round's GPU phase.
        let _ = tx_start.send(());

        let t_pdp = Instant::now();
        let hits = batch_oracle(&xs);
        let pdp_ms_round = t_pdp.elapsed().as_secs_f64() * 1e3;
        acc.pdp_ms += pdp_ms_round;
        acc.raw_hits += hits.len();

        let t_la = Instant::now();
        let t_resolve = Instant::now();
        let resolved = resolve_hit_relations_batched(inst, &hits, &xs, &ys);
        let la_resolve_ms = t_resolve.elapsed().as_secs_f64() * 1e3;
        let t_insert = Instant::now();
        for (hit, res) in hits.into_iter().zip(resolved) {
            if let Some((i1, s1, i2, s2)) = res {
                let terms = vec![(i1, sign_to_mod(s1, r)), (i2, sign_to_mod(s2, r))];
                acc.solver.insert_relation(terms, scalars[hit.target_idx as usize]);
            }
        }
        let la_insert_ms = t_insert.elapsed().as_secs_f64() * 1e3;
        let t_solve = Instant::now();
        acc.solution = acc.solver.solve();
        let la_solve_ms = t_solve.elapsed().as_secs_f64() * 1e3;
        acc.solved_vars = acc.solution.iter().filter(|v| v.is_some()).count();
        let la_total_ms = t_la.elapsed().as_secs_f64() * 1e3;
        acc.linalg_ms += la_total_ms;
        if std::env::var_os("PDP2HT_LA_TRACE").is_some() {
            eprintln!(
                "[pdp2ht-la-trace] round={} gen={:.3}ms pdp={:.3}ms | resolve={:.3}ms insert={:.3}ms solve={:.3}ms la_total={:.3}ms",
                round_idx,
                gen_ms,
                pdp_ms_round,
                la_resolve_ms,
                la_insert_ms,
                la_solve_ms,
                la_total_ms
            );
        }

        if acc.solved_vars >= min_solved {
            break;
        }
    }
}

/// Run offline relation collection + sparse Gaussian elimination using an arbitrary
/// `PDP2ht` batch oracle (either Blackwell CUDA `pdp2ht_launch_batch` or CPU reference).
fn run_cold_phase<F>(
    inst: &Pdp2htInstance,
    batch_size: usize,
    min_solved_pct: usize,
    mut batch_oracle: F,
    producer: Option<ColdProducer>,
) -> (Vec<Option<u64>>, ColdPhaseStats)
where
    F: FnMut(&[u64]) -> Vec<Pdp2htHit>,
{
    let t_all = Instant::now();
    let fb_size = inst.fb_points.len();
    let r = inst.curve.r;
    let odd_order = inst.curve.odd_order;
    let mut solver = SparseModSolver::new(fb_size, r);

    let mut targets_tested = 0usize;
    let mut raw_hits = 0usize;
    let mut target_gen_ms = 0.0f64;
    let mut pdp_ms = 0.0f64;
    let mut linalg_ms = 0.0f64;

    let min_solved = (fb_size * min_solved_pct).div_ceil(100);
    let mut solution = vec![None; fb_size];
    let mut solved_vars = 0usize;

    // K21: pipeline target generation ahead of the GPU and linear-algebra
    // phases. Cold rounds are independent: `next_scalar` is a deterministic
    // function of the round index and only the consumer touches the solver,
    // so a producer thread can generate round r+1 while the consumer runs
    // pdp(r) + la(r). Serial cold wall time becomes
    // gen(0) + sum_r max(gen, pdp+la) instead of the serial sum; when the
    // producer cannot keep up the consumer simply blocks on the channel, so
    // the pipelined loop is never slower than the serial one (up to channel
    // overhead). A batch generated after the break is discarded and its time
    // is not counted.
    //
    // Pacing: the producer starts round r+1 only when the consumer is about
    // to launch round r's GPU phase, so generation overlaps the GPU-bound
    // pdp window and spills only briefly into the CPU-bound la phase. A
    // continuously-running producer instead contends with la for cores and
    // measured 0.88x net under co-tenant load (load ~90); a nice'd producer
    // starved (gen 8ms -> 33ms/round) and was dropped. Round 0 is generated
    // unconditionally before the consumer starts.
    //
    // The pipeline only pays where cold runs multiple rounds of the
    // lane-parallel walk (`batch_size >= 131_072` = 256 full walker rounds):
    // smaller batches take the serial walk path (~1-5ms gen), their cold
    // phase is a single round with nothing to overlap, and the producer's
    // in-flight round at the break would add tail latency the serial loop
    // does not pay (measured: n23-cold 0.85x with the pipeline vs 1.0x
    // serial). Those sizes keep the original serial loop.
    if batch_size >= 131_072 {
        let mut acc = ColdAccum {
            targets_tested: 0,
            raw_hits: 0,
            target_gen_ms: 0.0,
            pdp_ms: 0.0,
            linalg_ms: 0.0,
            solver: SparseModSolver::new(fb_size, r),
            solution: vec![None; fb_size],
            solved_vars: 0,
        };
        match producer {
            // K27: use the producer spawned before the instance and GPU
            // context were built — cold round 0's generation already ran
            // (or is running) under the setup work instead of being
            // exposed at the head of the cold phase.
            Some(p) => {
                consume_cold_rounds(inst, min_solved, batch_oracle, &p.rx, &p.tx_start, &mut acc);
                // Retire the detached producer: dropping the start signal
                // makes a parked producer exit; a producer mid-generation
                // exits at its next send once rx closes with the struct.
                drop(p.tx_start);
                p.stop.store(true, Ordering::Relaxed);
            }
            // K21 original: scoped inline producer (the CPU reference test
            // and any caller that does not pre-spawn).
            None => {
                let stop = Arc::new(AtomicBool::new(false));
                let (tx, rx) = mpsc::channel::<(Vec<u64>, Vec<u64>, Vec<u64>, f64)>();
                let (tx_start, rx_start) = mpsc::channel::<()>();
                std::thread::scope(|s| {
                    let stop_p = stop.clone();
                    let tx_p = tx.clone();
                    s.spawn(move || {
                        let mut next_scalar = 1u64;
                        for round in 0..64 {
                            if round > 0 && rx_start.recv().is_err() {
                                break;
                            }
                            if stop_p.load(Ordering::Relaxed) {
                                break;
                            }
                            let t = Instant::now();
                            let (scalars, xs, ys) =
                                inst.curve
                                    .generate_target_batch(Point::Inf, next_scalar, batch_size);
                            let ms = t.elapsed().as_secs_f64() * 1e3;
                            next_scalar = (next_scalar + (batch_size as u64) * 3 + 17) % odd_order;
                            if next_scalar == 0 {
                                next_scalar = 1;
                            }
                            if tx_p.send((scalars, xs, ys, ms)).is_err() {
                                break;
                            }
                        }
                    });
                    // The consumer side only receives batches; dropping its
                    // sender lets a still-running producer exit at its next
                    // send.
                    drop(tx);
                    consume_cold_rounds(inst, min_solved, batch_oracle, &rx, &tx_start, &mut acc);
                    // Drop the start signal first so a producer parked on it
                    // exits instead of blocking the scope join.
                    drop(tx_start);
                    stop.store(true, Ordering::Relaxed);
                });
            }
        }
        targets_tested = acc.targets_tested;
        raw_hits = acc.raw_hits;
        target_gen_ms = acc.target_gen_ms;
        pdp_ms = acc.pdp_ms;
        linalg_ms = acc.linalg_ms;
        solution = acc.solution;
        solved_vars = acc.solved_vars;
        // The stats below read the relation counters off `solver`; the
        // pipelined path inserted through `acc.solver`, so transfer the
        // counters (same-module field access).
        solver.relations_accepted = acc.solver.relations_accepted;
        solver.rank = acc.solver.rank;
    } else {
        // Serial sizes: single-round cold, nothing to pipeline. A
        // pre-spawned producer (which the benchmark only passes for the
        // pipelined sizes) is retired here; dropping it closes rx and ends
        // the detached thread at its next wait.
        drop(producer);
        let mut next_scalar = 1u64;
        for _round in 0..64 {
            let t_gen = Instant::now();
            let (scalars, xs, ys) =
                inst.curve
                    .generate_target_batch(Point::Inf, next_scalar, batch_size);
            next_scalar = (next_scalar + (batch_size as u64) * 3 + 17) % odd_order;
            if next_scalar == 0 {
                next_scalar = 1;
            }
            target_gen_ms += t_gen.elapsed().as_secs_f64() * 1e3;
            targets_tested += xs.len();

            let t_pdp = Instant::now();
            let hits = batch_oracle(&xs);
            pdp_ms += t_pdp.elapsed().as_secs_f64() * 1e3;
            raw_hits += hits.len();

            let t_la = Instant::now();
            let resolved = resolve_hit_relations_batched(inst, &hits, &xs, &ys);
            for (hit, res) in hits.into_iter().zip(resolved) {
                if let Some((i1, s1, i2, s2)) = res {
                    let terms = vec![(i1, sign_to_mod(s1, r)), (i2, sign_to_mod(s2, r))];
                    solver.insert_relation(terms, scalars[hit.target_idx as usize]);
                }
            }
            solution = solver.solve();
            solved_vars = solution.iter().filter(|v| v.is_some()).count();
            linalg_ms += t_la.elapsed().as_secs_f64() * 1e3;

            if solved_vars >= min_solved {
                break;
            }
        }
    }

    let stats = ColdPhaseStats {
        fb_size,
        targets_tested,
        raw_hits,
        relations_total: solver.relations_accepted,
        rank: solver.rank,
        solved_vars,
        target_gen_ms,
        pdp_ms,
        linalg_ms,
        total_ms: t_all.elapsed().as_secs_f64() * 1e3,
    };
    (solution, stats)
}

/// K24 batched coordinate-only online target descent: advances every query
/// in lockstep. Each round generates one target batch per still-pending
/// descent, concatenates them into a SINGLE PDP2ht oracle call (one kernel
/// launch and one device synchronization for all descents instead of one per
/// descent — the per-launch device-sync floor dominated the sequential
/// version), and routes the returned hits back to their owning descent by
/// target range.
///
/// Bit-identity: the descents are fully independent (`fb_dlogs` is read-only,
/// every descent has its own `xs`/`scalars`/`ys`, and recovery is gated by an
/// independent `[k]G == Q` check, so any two hits passing it of the same
/// query yield the same `k mod r`). Per-descent inputs are identical to the
/// sequential walk (same `q`, same `start_scalar = 1337 % odd_order`, same
/// `batch_size`, same per-descent round budget), and hit order within a
/// launch is unchanged (one warp per target), so lockstep scheduling cannot
/// change any descent's outcome — only the number of device synchronizations.
fn solve_online_dlogs_batched<F>(
    inst: &Pdp2htInstance,
    fb_dlogs: &[Option<u64>],
    queries: &[Point],
    batch_size: usize,
    mut batch_oracle: F,
) -> Vec<Result<OnlinePhaseStats, String>>
where
    F: FnMut(&[u64]) -> Vec<Pdp2htHit>,
{
    let r = inst.curve.r;
    let odd_order = inst.curve.odd_order;
    let inv_h_odd = inv_mod(inst.curve.h_odd % r, r);
    let n_q = queries.len();
    let mut start_scalars = vec![1337u64 % odd_order; n_q];
    let mut attempts = vec![0usize; n_q];
    let mut results: Vec<Option<OnlinePhaseStats>> = (0..n_q).map(|_| None).collect();
    let t_start = Instant::now();

    for _round in 0..64 {
        // One target batch per still-pending descent, concatenated into the
        // oracle's target list. `offsets[i]`/`lens[i]` locate descent i's
        // targets in the combined list.
        let mut ss_all: Vec<u64> = Vec::new();
        let mut offsets = vec![0usize; n_q];
        let mut lens = vec![0usize; n_q];
        let mut gens: Vec<Option<(Vec<u64>, Vec<u64>, Vec<u64>)>> = vec![None; n_q];
        for i in 0..n_q {
            if results[i].is_some() {
                continue;
            }
            let (scalars, xs, ys) =
                inst.curve
                    .generate_target_batch(queries[i], start_scalars[i], batch_size);
            start_scalars[i] = (start_scalars[i] + (batch_size as u64) * 5 + 31) % odd_order;
            attempts[i] += xs.len();
            offsets[i] = ss_all.len();
            lens[i] = xs.len();
            ss_all.extend_from_slice(&xs);
            gens[i] = Some((scalars, xs, ys));
        }
        if ss_all.is_empty() {
            break; // every descent finished
        }

        // Single oracle call for all active descents.
        let hits = batch_oracle(&ss_all);

        // Route hits back by target range and resolve per descent, preserving
        // the sequential walk's first-passing-hit-wins semantics.
        for i in 0..n_q {
            let Some((scalars, xs, ys)) = gens[i].as_ref() else {
                continue; // descent was already finished this round
            };
            let lo = offsets[i];
            let hi = lo + lens[i];
            for hit in &hits {
                let ti = hit.target_idx as usize;
                if ti < lo || ti >= hi {
                    continue; // belongs to another descent
                }
                let local = ti - lo;
                let Some((i1, s1, i2, s2)) =
                    resolve_hit_relation(inst, *hit, xs[local], ys[local])
                else {
                    continue;
                };
                let (Some(u1), Some(u2)) = (fb_dlogs[i1], fb_dlogs[i2]) else {
                    continue;
                };
                // Q + [a]G_odd == s1 * P1 + s2 * P2, where Q = [k]G = [k * h_odd]G_odd
                // => k * h_odd + a == s1 * u1 + s2 * u2 (mod r)
                // => k == h_odd^(-1) * (s1 * u1 + s2 * u2 - a) (mod r)
                let term1 = mul_mod(sign_to_mod(s1, r), u1, r);
                let term2 = mul_mod(sign_to_mod(s2, r), u2, r);
                let rhs = sub_mod(add_mod(term1, term2, r), scalars[local] % r, r);
                let k = mul_mod(rhs, inv_h_odd, r);

                // Independent curve verification: [k]G == Q.
                if inst.curve.scalar_mul(inst.curve.g, k) == queries[i] {
                    results[i] = Some(OnlinePhaseStats {
                        attempts: attempts[i],
                        recovered_k: k,
                        total_ms: t_start.elapsed().as_secs_f64() * 1e3,
                    });
                    break;
                }
            }
        }
    }

    results
        .into_iter()
        .enumerate()
        .map(|(i, o)| {
            o.ok_or_else(|| {
                format!(
                    "online descent failed to recover discrete log after {} attempts",
                    attempts[i]
                )
            })
        })
        .collect()
}

/// Coordinate-only online target descent: takes ONLY `q: Point` (zero access to the secret
/// scalar `k`), searches `Q + [a]G` via the `PDP2ht` batch oracle, recovers `k mod r`,
/// and independently verifies `[k]G == Q`. Single-query wrapper over the K24 batched
/// descent machine (one descent per oracle round, identical semantics).
fn solve_target_dlog<F>(
    inst: &Pdp2htInstance,
    fb_dlogs: &[Option<u64>],
    q: Point,
    batch_size: usize,
    batch_oracle: F,
) -> Result<OnlinePhaseStats, String>
where
    F: FnMut(&[u64]) -> Vec<Pdp2htHit>,
{
    let mut results =
        solve_online_dlogs_batched(inst, fb_dlogs, std::slice::from_ref(&q), batch_size, batch_oracle);
    results
        .pop()
        .expect("single-query descent returns exactly one result")
}

// ============================================================================
// 8. Standard Koblitz benchmark curves (n = 19, 23, 29; a2 = 1)
// ============================================================================

/// x^19 + x^5 + x^2 + x + 1
const MOD_N19: u64 = (1u64 << 19) | (1 << 5) | (1 << 2) | (1 << 1) | 1;
/// x^23 + x^5 + 1
const MOD_N23: u64 = (1u64 << 23) | (1 << 5) | 1;
/// x^29 + x^2 + 1
const MOD_N29: u64 = (1u64 << 29) | (1 << 2) | 1;

// ============================================================================
// 9. Unit tests (CPU reference + Blackwell CUDA end-to-end benchmarks)
// ============================================================================

#[test]
fn cpu_koblitz_curve_and_pdp2ht_n19_e2e() {
    // Verify Koblitz curve construction (group order, prime subgroup r, cofactor, generator)
    // across all three benchmark degrees n = 19, 23, 29.
    for &(n, mod_full) in &[(19u32, MOD_N19), (23u32, MOD_N23), (29u32, MOD_N29)] {
        let c = KoblitzCurve::new(n, mod_full, 1);
        assert_eq!(c.field.mod_full, mod_full);
        assert_eq!(c.group_order, c.r * c.cofactor);
        assert!(c.is_on_curve(c.g));
        assert_eq!(c.scalar_mul(c.g, c.r), Point::Inf);
    }

    let curve = KoblitzCurve::new(19, MOD_N19, 1);
    let inst = Pdp2htInstance::build_geometric(curve, 8);
    let (fb_dlogs, cold) = run_cold_phase(&inst, 2048, 98, |ss| pdp2ht_cpu_batch(&inst, ss), None);
    assert!(
        cold.solved_vars >= (cold.fb_size * 98) / 100,
        "expected >= 98% solved factor base, got {}/{}",
        cold.solved_vars,
        cold.fb_size
    );

    // Coordinate-only target descent for 3 independent secret scalars.
    let mut online_ms = 0.0f64;
    let mut online_attempts = 0usize;
    for &secret_k in &[12_345u64, 98_765u64, inst.curve.r - 42] {
        let secret_k = secret_k % inst.curve.r;
        let q = inst.curve.scalar_mul(inst.curve.g, secret_k);
        let online = solve_target_dlog(&inst, &fb_dlogs, q, 256, |ss| pdp2ht_cpu_batch(&inst, ss))
            .expect("CPU online descent must succeed");
        assert_eq!(online.recovered_k, secret_k);
        assert_eq!(inst.curve.scalar_mul(inst.curve.g, online.recovered_k), q);
        online_ms += online.total_ms;
        online_attempts += online.attempts;
    }

    println!(
        "[CPU n=19 l=8] #E={} r={} h={} |FB|={} targets={} raw_hits={} rels={} rank={} solved={}/{} cold={:.2}ms (gen={:.2}ms pdp={:.2}ms la={:.2}ms) online_avg={:.2}ms ({} attempts)",
        inst.curve.group_order,
        inst.curve.r,
        inst.curve.cofactor,
        cold.fb_size,
        cold.targets_tested,
        cold.raw_hits,
        cold.relations_total,
        cold.rank,
        cold.solved_vars,
        cold.fb_size,
        cold.total_ms,
        cold.target_gen_ms,
        cold.pdp_ms,
        cold.linalg_ms,
        online_ms / 3.0,
        online_attempts
    );
}

/// Timing probe for the lane-parallel target walk: interleaves parallel and
/// serial batches of `K18_PROBE_COUNT` targets (default 262144, the n29-cold
/// size) and asserts the two paths agree bit-for-bit on every call. Prints
/// per-run and median wall times for A/B reference; not a performance gate.
#[test]
fn k18_gen_timing_probe() {
    let curve = KoblitzCurve::new(29, MOD_N29, 1);
    let count: usize = std::env::var("K18_PROBE_COUNT")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(262144);
    // Interleave so the first (cold-spawn) parallel call is an outlier, not
    // the median; medians reflect the warm steady state.
    let mut pars = Vec::new();
    let mut sers = Vec::new();
    let mut xs_ref: Option<Vec<u64>> = None;
    for _ in 0..5 {
        let t0 = Instant::now();
        let (_, xs, _) = curve.generate_target_batch(Point::Inf, 1, count);
        pars.push(t0.elapsed().as_secs_f64() * 1e3);
        xs_ref.get_or_insert_with(|| xs.clone());
        let t1 = Instant::now();
        let (_, xs2, _) = curve.generate_target_batch_serial(Point::Inf, 1, count);
        sers.push(t1.elapsed().as_secs_f64() * 1e3);
        assert_eq!(xs, xs2, "parallel and serial outputs differ");
        assert_eq!(xs_ref.as_ref().unwrap(), &xs, "parallel output varies across calls");
    }
    let med = |v: &Vec<f64>| {
        let mut s = v.clone();
        s.sort_by(|a, b| a.partial_cmp(b).unwrap());
        s[s.len() / 2]
    };
    eprintln!(
        "count={count} parallel runs={pars:?} med={:.2}ms serial runs={sers:?} med={:.2}ms bit_identical=true",
        med(&pars),
        med(&sers)
    );
}

/// The H-chain lane init in `generate_target_batch` must satisfy the original
/// per-lane scalar_mul contract exactly: every emitted target `(a, x, y)`
/// must equal `base_point + [a]G_odd` for its recorded scalar `a`.
#[test]
fn chain_init_targets_match_scalar_mul_contract() {
    let curve = KoblitzCurve::new(19, MOD_N19, 1);
    let q_base = curve.scalar_mul(curve.g, 0xF1E2D3);
    for &(base_point, start, count) in &[
        (Point::Inf, 1u64, 512usize),
        (Point::Inf, 12_345, 2048),
        (Point::Inf, curve.odd_order - 1, 1024), // wrap-around start
        (q_base, 777, 8192),
        // 131072 targets = 256 full walker rounds: the smallest batch that
        // takes the lane-parallel walk path.
        (Point::Inf, 1u64, 131_072),
    ] {
        let (scalars, xs, ys) = curve.generate_target_batch(base_point, start, count);
        assert_eq!(xs.len(), count);
        assert_eq!(ys.len(), count);
        for (i, ((&a, &x), &y)) in scalars.iter().zip(&xs).zip(&ys).enumerate() {
            let expected = curve.add(base_point, curve.scalar_mul(curve.g_odd, a));
            assert_eq!(
                expected,
                Point::Affine { x, y },
                "target {i} of (start={start}, count={count}) broke the [a]G_odd contract"
            );
        }
    }
}

/// Montgomery batch inversion must be bit-identical to per-element inversion
/// for every size and must leave zeros as zeros.
#[test]
fn batch_inv_matches_per_element_reference() {
    for &n in &[19u32, 23, 29] {
        let mod_full = match n {
            19 => MOD_N19,
            23 => MOD_N23,
            _ => MOD_N29,
        };
        let fld = Gf2n::new(n, mod_full);
        let mask = (1u64 << n) - 1;
        // Deterministic xorshift LCG over field elements.
        let mut state = 0x243F6A8885A308D3u64 ^ (n as u64);
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state & mask
        };
        for m in 1..=400usize {
            let mut vals: Vec<u64> = (0..m).map(|_| next()).collect();
            // Sprinkle zeros at varied densities and positions so every
            // group-boundary / all-zero-group case is exercised.
            for (i, v) in vals.iter_mut().enumerate() {
                if v.count_ones() % 7 == 0 || (m >= 8 && i % 8 == 0 && v.count_ones() % 3 == 0) {
                    *v = 0;
                }
            }
            let reference: Vec<u64> = vals.iter().map(|&v| fld.inv(v)).collect();
            let mut prefix = Vec::new();
            fld.batch_inv(&mut vals, &mut prefix);
            assert_eq!(vals, reference, "batch_inv mismatch at m={m} n={n}");
        }
        // All-zero vector must stay zero.
        let mut vals = vec![0u64; 512];
        let mut prefix = Vec::new();
        fld.batch_inv(&mut vals, &mut prefix);
        assert!(
            vals.iter().all(|&v| v == 0),
            "all-zero batch_inv must stay zero (n={n})"
        );
    }
}

#[cfg(pdp2ht_cuda)]
#[test]
fn gpu_pdp2ht_matches_cpu_bit_for_bit() {
    let curve = KoblitzCurve::new(19, MOD_N19, 1);
    let inst = Pdp2htInstance::build_geometric(curve, 8);
    let (_scalars, xs, _ys) = inst.curve.generate_target_batch(Point::Inf, 1, 2048);

    let mut cpu_hits = pdp2ht_cpu_batch(&inst, &xs);
    let mut gpu = cuda_ffi::Pdp2htGpuContext::new(&inst, xs.len(), 65_536)
        .expect("GPU context creation failed");
    let mut gpu_hits = gpu.search_batch(&xs).expect("GPU batch search failed");

    let key = |h: &Pdp2htHit| (h.target_idx, h.eps, h.u, h.x1, h.x2);
    cpu_hits.sort_unstable_by_key(key);
    gpu_hits.sort_unstable_by_key(key);
    assert_eq!(
        cpu_hits, gpu_hits,
        "GPU pdp2ht_launch_batch hits must match CPU reference bit-for-bit"
    );

    // Also verify pdp2ht_launch_single_enum on a hit-bearing target.
    assert!(!cpu_hits.is_empty(), "expected at least one hit in batch");
    let sample = cpu_hits[0];
    let s_val = xs[sample.target_idx as usize];
    let sys = host_project(&inst, s_val, sample.eps).expect("host_project must succeed");
    let single_hits = gpu
        .search_single_enum(&sys, sample.target_idx, sample.eps)
        .expect("GPU single_enum failed");
    assert!(
        single_hits.contains(&sample),
        "pdp2ht_launch_single_enum must reproduce the same hit"
    );

    println!(
        "[GPU==CPU Parity n=19 l=8] {} targets -> {} exact matching hits (batch + single_enum)",
        xs.len(),
        gpu_hits.len()
    );
}

#[cfg(pdp2ht_cuda)]
fn run_gpu_e2e_benchmark(n: u32, mod_full: u64, l: usize, cold_batch: usize, online_batch: usize) {
    let curve = KoblitzCurve::new(n, mod_full, 1);
    let setup_trace = std::env::var_os("PDP2HT_TRACE").is_some();
    let t_setup0 = Instant::now();
    // K27: pre-spawn the pipelined cold producer before the instance and
    // GPU context are built. Cold round 0's generation (~8ms under
    // co-tenant load) then overlaps the ~9ms of setup work instead of
    // being exposed at the head of the cold phase. Only the pipelined
    // sizes benefit (single-round sizes generate inline and would only
    // add a thread tail).
    let producer = if cold_batch >= 131_072 {
        let p = spawn_cold_producer(&curve, cold_batch);
        // K34: bounded pre-generation. Release two rounds up front so the
        // producer free-runs through the setup window (build_geometric +
        // context alloc + settle copy) and rounds 0-1 are ready when the
        // cold phase starts, instead of the consumer blocking on it every
        // round. Interleaved A/B at load ~100 (7 pairs): cold med 18.2ms vs
        // 21.2ms paced (P=0); the la phase stops competing with the producer
        // for CPU (6.6-14.0ms -> 5.9ms) and online_mean is unchanged. P=1
        // and P=3 tied P=2 within noise; 2 matched the setup-window capacity
        // probe (median 2 batches fit). Trailing unconsumed batches are
        // bounded by the existing drop(tx_start) + stop tail.
        for _ in 0..2 {
            if p.tx_start.send(()).is_err() {
                break;
            }
        }
        Some(p)
    } else {
        None
    };
    let inst = Pdp2htInstance::build_geometric(curve, l);
    let t_build = t_setup0.elapsed().as_secs_f64() * 1e3;
    let mut gpu = {
        let t_alloc0 = Instant::now();
        let g = cuda_ffi::Pdp2htGpuContext::new(&inst, cold_batch.max(online_batch), 262_144)
            .expect("GPU context init failed");
        let t_alloc = t_alloc0.elapsed().as_secs_f64() * 1e3;
        if setup_trace {
            eprintln!(
                "[pdp2ht-setup] n={n} build_geometric={t_build:.3}ms gpu_context_alloc={t_alloc:.3}ms"
            );
        }
        // K27: the first cudaMemcpy issued right after context creation
        // pays a one-time ~2.1ms driver cost (measured size-independent:
        // a 16-byte copy costs the same as the 2MB round-0 copy; a
        // >=2ms gap after new() avoids it entirely). With the pre-spawned
        // producer, cold round 0's H2D would be the first copy after
        // new() and eat that cost on the critical path. Absorb it here,
        // off the cold-phase timer, so round 0 rides the warm path. Only
        // needed when the producer was pre-spawned: the inline producer's
        // round-0 generation supplies the settle gap by itself.
        if producer.is_some() {
            // Self-contained tiny H2D (cuda_ffi's cudaMemcpy/cuda_check
            // are private to that module).
            extern "C" {
                fn cudaMemcpy(
                    dst: *mut std::os::raw::c_void,
                    src: *const std::os::raw::c_void,
                    count: usize,
                    kind: std::os::raw::c_int,
                ) -> std::os::raw::c_int;
            }
            let t_dc = Instant::now();
            let src = [0u64; 2];
            let mut dst = [0u64; 2];
            // SAFETY: 16-byte H2D into stack arrays; cudaMemcpy is
            // synchronous, so the stack values outlive the transfer.
            let code = unsafe {
                cudaMemcpy(
                    dst.as_mut_ptr().cast(),
                    src.as_ptr().cast(),
                    16,
                    1 /* cudaMemcpyHostToDevice */,
                )
            };
            assert_eq!(code, 0, "K27 settle cudaMemcpy failed: {code}");
            if setup_trace {
                eprintln!(
                    "[pdp2ht-setup] n={n} settle_dumycopy={:.3}ms",
                    t_dc.elapsed().as_secs_f64() * 1e3
                );
            }
        }
        g
    };

    // Warmup GPU kernel context once (not counted in curve solve or included cleanly).
    let (fb_dlogs, cold) = run_cold_phase(&inst, cold_batch, 98, |ss| {
        gpu.search_batch(ss).expect("GPU cold batch failed")
    }, producer);

    if cold.solved_vars < (cold.fb_size * 98) / 100 {
        panic!(
            "n={n} l={l}: expected >= 98% solved FB, got {}/{} (targets={}, raw_hits={}, rels={}, rank={}, cold={:.2}ms)",
            cold.solved_vars,
            cold.fb_size,
            cold.targets_tested,
            cold.raw_hits,
            cold.relations_total,
            cold.rank,
            cold.total_ms
        );
    }

    // Verify 3 independent coordinate-only targets Q = [k]G (solver never
    // sees k). K24: descend all three in lockstep through ONE oracle launch
    // per round instead of three sequential descents (three device
    // synchronizations) — the descents are independent, so the results are
    // identical.
    let test_scalars = [
        (inst.curve.r / 3) ^ 0x5a5a,
        (inst.curve.r / 7) + 12_345,
        inst.curve.r - 1337,
    ];
    let secret_ks: Vec<u64> = test_scalars
        .iter()
        .map(|&raw_k| (raw_k % (inst.curve.r - 1)) + 1)
        .collect();
    let queries: Vec<Point> = secret_ks
        .iter()
        .map(|&k| inst.curve.scalar_mul(inst.curve.g, k))
        .collect();
    let online_t0 = Instant::now();
    let online_results = solve_online_dlogs_batched(
        &inst,
        &fb_dlogs,
        &queries,
        online_batch,
        |ss| gpu.search_batch(ss).expect("GPU online batch failed"),
    );
    let online_wall_ms = online_t0.elapsed().as_secs_f64() * 1e3;
    let mut online_times = Vec::new();
    let mut verified_logs = Vec::new();
    for (i, online) in online_results.into_iter().enumerate() {
        let online = online.expect("GPU online target descent must succeed");
        assert_eq!(
            online.recovered_k, secret_ks[i],
            "n={n}: recovered discrete log mismatch"
        );
        assert_eq!(
            inst.curve.scalar_mul(inst.curve.g, online.recovered_k),
            queries[i],
            "n={n}: [k]G == Q verification failed"
        );
        online_times.push(online.total_ms);
        verified_logs.push(online.recovered_k);
    }

    let mean_online_ms = online_times.iter().sum::<f64>() / (online_times.len() as f64);
    println!(
        "[GPU E2E Koblitz n={n} l={l}] #E={} r={} h={} |FB|={} | targets={} raw_hits={} rels={} rank={} solved={}/{} | cold={:.2}ms (gen={:.2}ms pdp_gpu={:.2}ms la={:.2}ms) | online_mean={:.2}ms online_wall={:.2}ms | verified_k={:?}",
        inst.curve.group_order,
        inst.curve.r,
        inst.curve.cofactor,
        cold.fb_size,
        cold.targets_tested,
        cold.raw_hits,
        cold.relations_total,
        cold.rank,
        cold.solved_vars,
        cold.fb_size,
        cold.total_ms,
        cold.target_gen_ms,
        cold.pdp_ms,
        cold.linalg_ms,
        mean_online_ms,
        online_wall_ms,
        verified_logs
    );
}

#[cfg(pdp2ht_cuda)]
#[test]
fn gpu_koblitz_n19_n23_n29_end_to_end() {
    run_gpu_e2e_benchmark(19, MOD_N19, 8, 4_096, 256);
    run_gpu_e2e_benchmark(23, MOD_N23, 9, 32_768, 512);
    run_gpu_e2e_benchmark(29, MOD_N29, 12, 262_144, 1_024);
}

/// K22 bit-identity: the batched resolver must return exactly the per-hit
/// resolver's results — same Some/None, same indices, same signs — over
/// synthetic hits exercising all four sign combinations, the i1 == i2
/// doubling check, FB misses, and non-matching targets, on all three fields.
#[test]
fn k22_batched_resolver_matches_per_hit() {
    for (n, mod_full) in [(19u32, MOD_N19), (23, MOD_N23), (29, MOD_N29)] {
        let curve = KoblitzCurve::new(n, mod_full, 1);
        let inst = Pdp2htInstance::build_geometric(curve, 12);
        let m = inst.fb_points.len();

        // An x-coordinate guaranteed to miss the FB table: an actual
        // non-FB entry, or — if every slot is filled — an out-of-range one.
        let miss_x = (1..inst.x_to_fb.len())
            .find(|&x| inst.x_to_fb[x] == u32::MAX)
            .map_or(u64::MAX, |x| x as u64);

        let mut state = 0x9e37_79b9_7f4a_7c15u64 ^ (n as u64);
        let mut rnd = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };

        const N_HITS: usize = 6_000;
        let mut hits = Vec::with_capacity(N_HITS);
        let mut xs = Vec::with_capacity(N_HITS);
        let mut ys = Vec::with_capacity(N_HITS);
        for j in 0..N_HITS {
            let i1 = (rnd() % m as u64) as usize;
            // Every 7th hit reuses the same FB point (i1 == i2, doubling
            // check); every 11th hit uses an x that is not in the FB table.
            let i2 = if j % 7 == 0 { i1 } else { (rnd() % m as u64) as usize };
            let (x1, y1) = inst.fb_points[i1];
            let (x2, y2) = inst.fb_points[i2];
            let x1 = if j % 11 == 0 { miss_x } else { x1 };
            let p1 = Point::Affine { x: x1, y: y1 };
            let p2 = Point::Affine { x: x2, y: y2 };
            let neg_p2 = Point::Affine { x: x2, y: x2 ^ y2 };
            // Targets cover s, d, -d, -s, ±2P, a random non-matching point,
            // and a miss coordinate; Inf maps to an unmatchable affine pair.
            let target = match rnd() % 8 {
                0 => inst.curve.add(p1, p2),
                1 => inst.curve.add(p1, neg_p2),
                2 => inst.curve.neg(inst.curve.add(p1, p2)),
                3 => inst.curve.neg(inst.curve.add(p1, neg_p2)),
                4 => inst.curve.double(p1),
                5 => inst.curve.neg(inst.curve.double(p1)),
                6 => Point::Affine {
                    x: rnd() % (1u64 << n),
                    y: rnd() % (1u64 << n),
                },
                _ => Point::Affine { x: miss_x, y: 0 },
            };
            let (tx, ty) = match target {
                Point::Affine { x, y } => (x, y),
                Point::Inf => (u64::MAX, u64::MAX),
            };
            hits.push(Pdp2htHit {
                target_idx: j as u32,
                eps: 0,
                u: 0,
                x1,
                x2,
            });
            xs.push(tx);
            ys.push(ty);
        }

        let per_hit: Vec<Option<(usize, i8, usize, i8)>> = hits
            .iter()
            .map(|h| {
                resolve_hit_relation(
                    &inst,
                    *h,
                    xs[h.target_idx as usize],
                    ys[h.target_idx as usize],
                )
            })
            .collect();
        let batched = resolve_hit_relations_batched(&inst, &hits, &xs, &ys);
        assert_eq!(per_hit, batched, "n={n}: batched resolver diverged from per-hit");

        // The comparison must not be vacuous: matching targets across all
        // sign combinations resolve on both paths.
        let n_some = per_hit.iter().filter(|r| r.is_some()).count();
        assert!(
            n_some >= N_HITS / 4,
            "n={n}: only {n_some}/{N_HITS} hits resolved"
        );
    }
}
