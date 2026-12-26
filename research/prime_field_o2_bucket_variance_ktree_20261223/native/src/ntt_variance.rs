//! Exact 64-bit Number-Theoretic Transform (NTT) modulo `P_NTT = 29 * 2^57 + 1`,
//! exact whole-group `N^2` O2 agreement-kernel relative bucket variance `W`,
//! empirical Latin-square quasigroup / unconstrained MLE optimizer,
//! 2,000,000-pair 20-block delete-1 jackknife debiasing, and scaling OLS fits.

use crate::fp_curve::{
    legendre_symbol, sha256_decimal_str_mod, sha256_x_even_mod, sha256_xy_mod, AffinePoint,
    SplitMix64,
};
use std::thread;

pub const NTT_P: u64 = 4_179_340_454_199_820_289; // 29 * 2^57 + 1 < 2^62; 4 * NTT_P < 2^64!
const TWO_P: u64 = 2 * NTT_P;
pub const NTT_G: u64 = 3;
// Since NTT_P = 29 * 2^57 + 1, NTT_P * (NTT_P - 2) = 29^2 * 2^114 - 1 == -1 (mod 2^64)!
const MONT_NEG_INV: u64 = NTT_P - 2;
const MONT_R1: u64 = ((1u128 << 64) % (NTT_P as u128)) as u64; // 2^64 mod P

#[inline]
fn shoup_precomp(w: u64) -> u64 {
    (((w as u128) << 64) / (NTT_P as u128)) as u64
}

/// Branchless Shoup modular multiplication: for any `a < 4*P < 2^64` and `w < P`,
/// returns `(a * w) mod P` lazily reduced into `[0, 2*P)` using 1 mulhi + 2 imul + 1 sub!
#[inline(always)]
fn shoup_mul(a: u64, w: u64, w_shoup: u64) -> u64 {
    let q = (((a as u128) * (w_shoup as u128)) >> 64) as u64;
    a.wrapping_mul(w).wrapping_sub(q.wrapping_mul(NTT_P))
}

#[inline]
fn mont_r2() -> u64 {
    let r1 = MONT_R1 as u128;
    ((r1 * r1) % (NTT_P as u128)) as u64
}

#[inline(always)]
fn mont_reduce_lazy(x: u128) -> u64 {
    let m = (x as u64).wrapping_mul(MONT_NEG_INV);
    ((x + (m as u128) * (NTT_P as u128)) >> 64) as u64
}

#[inline]
fn mont_reduce(x: u128) -> u64 {
    let t = mont_reduce_lazy(x);
    if t >= NTT_P { t - NTT_P } else { t }
}

#[inline]
fn to_mont(x: u64) -> u64 {
    mont_reduce((x as u128) * (mont_r2() as u128))
}

#[inline]
fn from_mont(x: u64) -> u64 {
    mont_reduce(x as u128)
}

#[inline]
fn mont_mul(a: u64, b: u64) -> u64 {
    mont_reduce((a as u128) * (b as u128))
}

#[inline]
fn ntt_add(a: u64, b: u64) -> u64 {
    let s = a + b;
    if s >= NTT_P { s - NTT_P } else { s }
}

#[inline]
fn ntt_sub(a: u64, b: u64) -> u64 {
    if a >= b { a - b } else { a + NTT_P - b }
}

#[inline]
fn ntt_mul(a: u64, b: u64) -> u64 {
    ((a as u128 * b as u128) % (NTT_P as u128)) as u64
}

/// Choose optimal exact NTT length for group order `n`: uses `L = n.next_power_of_two()`
/// with exact `O((2n-L)^2)` triangle wrap-around correction whenever `2n - 1 - L <= 4096`
/// (cuts `19b`, `18b`, `16b`, `15b`, `14b`, `13b` NTT lengths & RAM in half bit-identically!).
#[inline]
pub fn optimal_ntt_len(n: usize) -> usize {
    let half_l = n.next_power_of_two();
    if 2 * n - 1 <= half_l || (2 * n - 1 - half_l) <= 4096 {
        half_l
    } else {
        (2 * n - 1).next_power_of_two()
    }
}

pub fn ntt_pow(mut base: u64, mut exp: u64) -> u64 {
    let mut acc = 1u64;
    base %= NTT_P;
    for _ in 0..64 {
        if exp == 0 {
            break;
        }
        if (exp & 1) == 1 {
            acc = ntt_mul(acc, base);
        }
        base = ntt_mul(base, base);
        exp >>= 1;
    }
    acc
}

type R4Twiddle = (u64, u64, u64, u64, u64, u64);

/// Precomputed zero-allocation, zero-bit-reversal Radix-4/2 Harvey/Shoup NTT plan (DIF forward -> DIT inverse!).
pub struct NttPlan {
    n: usize,
    /// Standard-domain twiddles `(w, shoup_precomp(w))` per radix-2 stage
    fwd_shoup: Vec<Vec<(u64, u64)>>,
    inv_shoup: Vec<Vec<(u64, u64)>>,
    /// Precomputed radix-4 stage twiddles `[(w1, w1s, w2, w2s, w3, w3s)]` for stage pair `(s_hi, s_hi - 1)`
    /// indexed by `s_hi` (`len = 2 << s_hi`, `q = 1 << (s_hi - 1)`), empty for `s_hi == 0`
    fwd_r4: Vec<Vec<R4Twiddle>>,
    inv_r4: Vec<Vec<R4Twiddle>>,
    img_fwd: (u64, u64),
    img_inv: (u64, u64),
    /// Montgomery twiddles retained for `exec_mont` (Parseval exact tensor on small curves)
    fwd_stages: Vec<Vec<u64>>,
    inv_stages: Vec<Vec<u64>>,
    n_inv_std: u64,
    n_inv_m: u64,
    bitrev: Vec<u32>,
}

impl NttPlan {
    pub fn new(n: usize) -> Self {
        assert!(n.is_power_of_two());
        let mut bitrev = vec![0u32; n];
        let mut j = 0usize;
        for slot in bitrev.iter_mut().skip(1) {
            let mut bit = n >> 1;
            while (j & bit) != 0 {
                j ^= bit;
                bit >>= 1;
            }
            j ^= bit;
            *slot = j as u32;
        }
        let one_m = to_mont(1);
        let mut fwd_shoup = Vec::new();
        let mut inv_shoup = Vec::new();
        let mut fwd_stages = Vec::new();
        let mut inv_stages = Vec::new();
        let mut len = 2usize;
        while len <= n {
            let root_exp = (NTT_P - 1) / (len as u64);
            let w_raw = ntt_pow(NTT_G, root_exp);
            let w_inv_raw = ntt_pow(w_raw, NTT_P - 2);
            let w_fwd = to_mont(w_raw);
            let w_inv = to_mont(w_inv_raw);
            let half = len >> 1;
            let mut sf = Vec::with_capacity(half);
            let mut si = Vec::with_capacity(half);
            let mut tf = Vec::with_capacity(half);
            let mut ti = Vec::with_capacity(half);
            let mut wrf = 1u64;
            let mut wri = 1u64;
            let mut wf = one_m;
            let mut wi = one_m;
            for _ in 0..half {
                sf.push((wrf, shoup_precomp(wrf)));
                si.push((wri, shoup_precomp(wri)));
                tf.push(wf);
                ti.push(wi);
                wrf = ntt_mul(wrf, w_raw);
                wri = ntt_mul(wri, w_inv_raw);
                wf = mont_mul(wf, w_fwd);
                wi = mont_mul(wi, w_inv);
            }
            fwd_shoup.push(sf);
            inv_shoup.push(si);
            fwd_stages.push(tf);
            inv_stages.push(ti);
            len <<= 1;
        }
        let num_stages = fwd_shoup.len();
        let mut fwd_r4 = vec![Vec::new(); num_stages];
        let mut inv_r4 = vec![Vec::new(); num_stages];
        for s_hi in 1..num_stages {
            let q = 1usize << (s_hi - 1);
            let tw_hi_f = &fwd_shoup[s_hi];
            let tw_lo_f = &fwd_shoup[s_hi - 1];
            let tw_hi_i = &inv_shoup[s_hi];
            let tw_lo_i = &inv_shoup[s_hi - 1];
            let mut rf = Vec::with_capacity(q);
            let mut ri = Vec::with_capacity(q);
            for k in 0..q {
                let (w1f, w1fs) = tw_hi_f[k];
                let (w2f, w2fs) = tw_lo_f[k];
                let w3f = ntt_mul(w1f, w2f);
                rf.push((w1f, w1fs, w2f, w2fs, w3f, shoup_precomp(w3f)));

                let (w1i, w1is) = tw_hi_i[k];
                let (w2i, w2is) = tw_lo_i[k];
                let w3i = ntt_mul(w1i, w2i);
                ri.push((w1i, w1is, w2i, w2is, w3i, shoup_precomp(w3i)));
            }
            fwd_r4[s_hi] = rf;
            inv_r4[s_hi] = ri;
        }
        let w4_raw = ntt_pow(NTT_G, (NTT_P - 1) / 4);
        let w4_inv_raw = ntt_pow(w4_raw, NTT_P - 2);
        let n_inv_std = ntt_pow(n as u64, NTT_P - 2);
        Self {
            n,
            fwd_shoup,
            inv_shoup,
            fwd_r4,
            inv_r4,
            img_fwd: (w4_raw, shoup_precomp(w4_raw)),
            img_inv: (w4_inv_raw, shoup_precomp(w4_inv_raw)),
            fwd_stages,
            inv_stages,
            n_inv_std,
            n_inv_m: to_mont(n_inv_std),
            bitrev,
        }
    }

    #[inline(always)]
    fn dif_r4_pass_sparse(&self, slice: &mut [u64], s_hi: usize) {
        let q = 1usize << (s_hi - 1);
        let len = q << 2;
        let tws = &self.fwd_r4[s_hi];
        let (img, imgs) = self.img_fwd;
        for chunk in slice.chunks_exact_mut(len) {
            let (ab, cd) = chunk.split_at_mut(2 * q);
            let (c0, c1) = ab.split_at_mut(q);
            let (c2, c3) = cd.split_at_mut(q);
            for ((((x0, x1), x2), x3), &(w1, w1s, w2, w2s, w3, w3s)) in c0
                .iter_mut()
                .zip(c1.iter_mut())
                .zip(c2.iter_mut())
                .zip(c3.iter_mut())
                .zip(tws.iter())
            {
                let raw0 = *x0;
                let raw1 = *x1;
                let raw2 = *x2;
                let raw3 = *x3;
                if (raw0 | raw1 | raw2 | raw3) == 0 {
                    continue;
                }
                let mut a0 = raw0; if a0 >= TWO_P { a0 -= TWO_P; }
                let mut a1 = raw1; if a1 >= TWO_P { a1 -= TWO_P; }
                let mut a2 = raw2; if a2 >= TWO_P { a2 -= TWO_P; }
                let mut a3 = raw3; if a3 >= TWO_P { a3 -= TWO_P; }
                let mut t0 = a0 + a2; if t0 >= TWO_P { t0 -= TWO_P; }
                let mut t1 = a0 + TWO_P - a2; if t1 >= TWO_P { t1 -= TWO_P; }
                let mut t2 = a1 + a3; if t2 >= TWO_P { t2 -= TWO_P; }
                let t3 = shoup_mul(a1 + TWO_P - a3, img, imgs);
                *x0 = t0 + t2;
                *x1 = shoup_mul(t0 + TWO_P - t2, w2, w2s);
                *x2 = shoup_mul(t1 + t3, w1, w1s);
                *x3 = shoup_mul(t1 + TWO_P - t3, w3, w3s);
            }
        }
    }

    #[inline(always)]
    fn dif_r4_pass(&self, slice: &mut [u64], s_hi: usize) {
        let q = 1usize << (s_hi - 1);
        let len = q << 2;
        let tws = &self.fwd_r4[s_hi];
        let (img, imgs) = self.img_fwd;
        for chunk in slice.chunks_exact_mut(len) {
            let (ab, cd) = chunk.split_at_mut(2 * q);
            let (c0, c1) = ab.split_at_mut(q);
            let (c2, c3) = cd.split_at_mut(q);
            // `k == 0`: w1 = w2 = w3 = 1 -> ONLY 1 multiply (`img`) instead of 4!
            {
                let mut a0 = c0[0]; if a0 >= TWO_P { a0 -= TWO_P; }
                let mut a1 = c1[0]; if a1 >= TWO_P { a1 -= TWO_P; }
                let mut a2 = c2[0]; if a2 >= TWO_P { a2 -= TWO_P; }
                let mut a3 = c3[0]; if a3 >= TWO_P { a3 -= TWO_P; }
                let mut t0 = a0 + a2; if t0 >= TWO_P { t0 -= TWO_P; }
                let mut t1 = a0 + TWO_P - a2; if t1 >= TWO_P { t1 -= TWO_P; }
                let mut t2 = a1 + a3; if t2 >= TWO_P { t2 -= TWO_P; }
                let t3 = shoup_mul(a1 + TWO_P - a3, img, imgs);
                c0[0] = t0 + t2;
                c1[0] = t0 + TWO_P - t2;
                c2[0] = t1 + t3;
                c3[0] = t1 + TWO_P - t3;
            }
            for ((((x0, x1), x2), x3), &(w1, w1s, w2, w2s, w3, w3s)) in c0[1..]
                .iter_mut()
                .zip(c1[1..].iter_mut())
                .zip(c2[1..].iter_mut())
                .zip(c3[1..].iter_mut())
                .zip(tws[1..].iter())
            {
                let mut a0 = *x0; if a0 >= TWO_P { a0 -= TWO_P; }
                let mut a1 = *x1; if a1 >= TWO_P { a1 -= TWO_P; }
                let mut a2 = *x2; if a2 >= TWO_P { a2 -= TWO_P; }
                let mut a3 = *x3; if a3 >= TWO_P { a3 -= TWO_P; }
                let mut t0 = a0 + a2; if t0 >= TWO_P { t0 -= TWO_P; }
                let mut t1 = a0 + TWO_P - a2; if t1 >= TWO_P { t1 -= TWO_P; }
                let mut t2 = a1 + a3; if t2 >= TWO_P { t2 -= TWO_P; }
                let t3 = shoup_mul(a1 + TWO_P - a3, img, imgs);
                *x0 = t0 + t2;
                *x1 = shoup_mul(t0 + TWO_P - t2, w2, w2s);
                *x2 = shoup_mul(t1 + t3, w1, w1s);
                *x3 = shoup_mul(t1 + TWO_P - t3, w3, w3s);
            }
        }
    }

    #[inline(always)]
    fn dif_r2_pass(&self, slice: &mut [u64], s: usize) {
        let half = 1usize << s;
        let len = half << 1;
        let twiddles = &self.fwd_shoup[s];
        for chunk in slice.chunks_exact_mut(len) {
            let (lo, hi) = chunk.split_at_mut(half);
            for ((lo_k, hi_k), &(w, ws)) in lo.iter_mut().zip(hi.iter_mut()).zip(twiddles.iter()) {
                let mut u = *lo_k; if u >= TWO_P { u -= TWO_P; }
                let mut v = *hi_k; if v >= TWO_P { v -= TWO_P; }
                *lo_k = u + v;
                *hi_k = shoup_mul(u + TWO_P - v, w, ws);
            }
        }
    }

    #[inline(always)]
    fn dit_r4_pass(&self, slice: &mut [u64], s_hi: usize) {
        let q = 1usize << (s_hi - 1);
        let len = q << 2;
        let tws = &self.inv_r4[s_hi];
        let (img, imgs) = self.img_inv;
        for chunk in slice.chunks_exact_mut(len) {
            let (ab, cd) = chunk.split_at_mut(2 * q);
            let (c0, c1) = ab.split_at_mut(q);
            let (c2, c3) = cd.split_at_mut(q);
            // `k == 0`: w1 = w2 = w3 = 1 -> ONLY 1 multiply (`img_inv`) instead of 4!
            {
                let mut b0 = c0[0]; if b0 >= TWO_P { b0 -= TWO_P; }
                let mut b1 = c1[0]; if b1 >= TWO_P { b1 -= TWO_P; }
                let mut b2 = c2[0]; if b2 >= TWO_P { b2 -= TWO_P; }
                let mut b3 = c3[0]; if b3 >= TWO_P { b3 -= TWO_P; }
                let mut t0 = b0 + b1; if t0 >= TWO_P { t0 -= TWO_P; }
                let mut t1 = b0 + TWO_P - b1; if t1 >= TWO_P { t1 -= TWO_P; }
                let mut t2 = b2 + b3; if t2 >= TWO_P { t2 -= TWO_P; }
                let t3 = shoup_mul(b2 + TWO_P - b3, img, imgs);
                c0[0] = t0 + t2;
                c1[0] = t1 + t3;
                c2[0] = t0 + TWO_P - t2;
                c3[0] = t1 + TWO_P - t3;
            }
            for ((((x0, x1), x2), x3), &(w1, w1s, w2, w2s, w3, w3s)) in c0[1..]
                .iter_mut()
                .zip(c1[1..].iter_mut())
                .zip(c2[1..].iter_mut())
                .zip(c3[1..].iter_mut())
                .zip(tws[1..].iter())
            {
                let mut b0 = *x0; if b0 >= TWO_P { b0 -= TWO_P; }
                let b1 = shoup_mul(*x1, w2, w2s);
                let b2 = shoup_mul(*x2, w1, w1s);
                let b3 = shoup_mul(*x3, w3, w3s);
                let mut t0 = b0 + b1; if t0 >= TWO_P { t0 -= TWO_P; }
                let mut t1 = b0 + TWO_P - b1; if t1 >= TWO_P { t1 -= TWO_P; }
                let mut t2 = b2 + b3; if t2 >= TWO_P { t2 -= TWO_P; }
                let t3 = shoup_mul(b2 + TWO_P - b3, img, imgs);
                *x0 = t0 + t2;
                *x1 = t1 + t3;
                *x2 = t0 + TWO_P - t2;
                *x3 = t1 + TWO_P - t3;
            }
        }
    }

    #[inline(always)]
    fn dit_r2_pass(&self, slice: &mut [u64], s: usize) {
        let half = 1usize << s;
        let len = half << 1;
        let twiddles = &self.inv_shoup[s];
        for chunk in slice.chunks_exact_mut(len) {
            let (lo, hi) = chunk.split_at_mut(half);
            for ((lo_k, hi_k), &(w, ws)) in lo.iter_mut().zip(hi.iter_mut()).zip(twiddles.iter()) {
                let mut u = *lo_k; if u >= TWO_P { u -= TWO_P; }
                let v = shoup_mul(*hi_k, w, ws);
                *lo_k = u + v;
                *hi_k = u + TWO_P - v;
            }
        }
    }

    /// Radix-4/2 Harvey/Shoup Gentleman-Sande DIF forward NTT for a sparse indicator vector `inv_locs`:
    /// fuses top stage `num_stages - 1` with scatter (zero multiplies!) and runs radix-4 passes (2x fewer DRAM sweeps!).
    #[inline]
    pub fn exec_dif_fwd_indicator(&self, a: &mut [u64], locs: &[u32]) {
        debug_assert_eq!(a.len(), self.n);
        const TILE: usize = 16_384;
        let num_stages = self.fwd_shoup.len();
        a.fill(0);
        if num_stages == 0 {
            for &idx in locs {
                a[idx as usize] = 1;
            }
            return;
        }
        // Fused top stage `s = num_stages - 1` (`half = n / 2`): zero multiplications!
        let top_half = self.n >> 1;
        let top_tw = &self.fwd_shoup[num_stages - 1];
        for &idx in locs {
            let k = idx as usize;
            if k < top_half {
                a[k] = 1;
                a[k + top_half] = top_tw[k].0;
            } else {
                let lo_k = k - top_half;
                if a[lo_k] == 0 {
                    a[lo_k] = 1;
                    a[k] = NTT_P - top_tw[lo_k].0;
                } else {
                    a[lo_k] = 2;
                    a[k] = 0;
                }
            }
        }

        let tile_stages = if self.n > TILE { 14usize } else { num_stages - 1 };
        let mut s_rem = num_stages - 1;

        // Large-stride stages (`tile_stages .. num_stages - 1`) in radix-4 pairs (zero-skip first sparse pass!)
        let mut first_large = true;
        while s_rem >= tile_stages + 2 {
            if first_large {
                self.dif_r4_pass_sparse(a, s_rem - 1);
                first_large = false;
            } else {
                self.dif_r4_pass(a, s_rem - 1);
            }
            s_rem -= 2;
        }
        if s_rem > tile_stages {
            self.dif_r2_pass(a, s_rem - 1);
        }

        // L2-resident tiled stages (`0 .. tile_stages`) in radix-4 pairs + zero-mul `s = 0`!
        let block = if self.n > TILE { TILE } else { self.n };
        let (img, imgs) = self.img_fwd;
        for tile in a.chunks_exact_mut(block) {
            let mut sr = tile_stages;
            while sr >= 3 {
                self.dif_r4_pass(tile, sr - 1);
                sr -= 2;
            }
            if sr == 2 {
                // Fused `s = 1` + `s = 0` (`len = 4`): ONLY ONE multiply (`img`) per 4 elements!
                for [x0, x1, x2, x3] in tile.as_chunks_mut::<4>().0 {
                    let mut a0 = *x0; if a0 >= TWO_P { a0 -= TWO_P; }
                    let mut a1 = *x1; if a1 >= TWO_P { a1 -= TWO_P; }
                    let mut a2 = *x2; if a2 >= TWO_P { a2 -= TWO_P; }
                    let mut a3 = *x3; if a3 >= TWO_P { a3 -= TWO_P; }
                    let mut t0 = a0 + a2; if t0 >= TWO_P { t0 -= TWO_P; }
                    let mut t1 = a0 + TWO_P - a2; if t1 >= TWO_P { t1 -= TWO_P; }
                    let mut t2 = a1 + a3; if t2 >= TWO_P { t2 -= TWO_P; }
                    let t3 = shoup_mul(a1 + TWO_P - a3, img, imgs);
                    *x0 = t0 + t2;
                    *x1 = t0 + TWO_P - t2;
                    *x2 = t1 + t3;
                    *x3 = t1 + TWO_P - t3;
                }
            } else if sr == 1 {
                for [x0, x1] in tile.as_chunks_mut::<2>().0 {
                    let mut u = *x0; if u >= TWO_P { u -= TWO_P; }
                    let mut v = *x1; if v >= TWO_P { v -= TWO_P; }
                    *x0 = u + v;
                    *x1 = u + TWO_P - v;
                }
            }
        }
    }

    /// Radix-4/2 Harvey/Shoup Cooley-Tukey DIT inverse NTT fused with final scaling AND mod-`n` folding!
    #[inline]
    pub fn exec_dit_inv_and_fold(
        &self,
        a: &mut [u64],
        scale_std: u64,
        scale_shoup: u64,
        h: &[usize],
        trow: &mut [u64],
    ) {
        debug_assert_eq!(a.len(), self.n);
        const TILE: usize = 16_384;
        let num_stages = self.inv_shoup.len();
        let tile_stages = if self.n > TILE { 14usize } else { num_stages };
        let block = if self.n > TILE { TILE } else { self.n };
        let (img, imgs) = self.img_inv;

        // L2-resident tiled stages (`0 .. tile_stages`)
        for tile in a.chunks_exact_mut(block) {
            let mut s = 0usize;
            if tile_stages >= 2 {
                // Fused `s = 0` + `s = 1` (`len = 4`): ONLY ONE multiply (`img_inv`) per 4 elements!
                for [x0, x1, x2, x3] in tile.as_chunks_mut::<4>().0 {
                    let mut b0 = *x0; if b0 >= TWO_P { b0 -= TWO_P; }
                    let mut b1 = *x1; if b1 >= TWO_P { b1 -= TWO_P; }
                    let mut b2 = *x2; if b2 >= TWO_P { b2 -= TWO_P; }
                    let mut b3 = *x3; if b3 >= TWO_P { b3 -= TWO_P; }
                    let mut t0 = b0 + b1; if t0 >= TWO_P { t0 -= TWO_P; }
                    let mut t1 = b0 + TWO_P - b1; if t1 >= TWO_P { t1 -= TWO_P; }
                    let mut t2 = b2 + b3; if t2 >= TWO_P { t2 -= TWO_P; }
                    let t3 = shoup_mul(b2 + TWO_P - b3, img, imgs);
                    *x0 = t0 + t2;
                    *x1 = t1 + t3;
                    *x2 = t0 + TWO_P - t2;
                    *x3 = t1 + TWO_P - t3;
                }
                s = 2;
            } else if tile_stages == 1 {
                for [x0, x1] in tile.as_chunks_mut::<2>().0 {
                    let mut u = *x0; if u >= TWO_P { u -= TWO_P; }
                    let mut v = *x1; if v >= TWO_P { v -= TWO_P; }
                    *x0 = u + v;
                    *x1 = u + TWO_P - v;
                }
                s = 1;
            }
            while s + 2 <= tile_stages {
                self.dit_r4_pass(tile, s + 1);
                s += 2;
            }
            if s < tile_stages {
                self.dit_r2_pass(tile, s);
            }
        }
        // Large-stride stages (`tile_stages .. num_stages`) in radix-4 pairs
        let mut s = tile_stages;
        while s + 2 <= num_stages {
            self.dit_r4_pass(a, s + 1);
            s += 2;
        }
        if s < num_stages {
            self.dit_r2_pass(a, s);
        }

        // Branchless final Shoup scaling + exact mod-P reduction + fold mod N directly onto `trow`!
        // Because `c_s[r] + c_s[r + n] <= N << P`, combine `a[r] + a[r + n]` BEFORE scaling -> 2x fewer muls!
        let n = h.len();
        let tail_len = (self.n - n).min(n);
        for (r, &hr) in h.iter().enumerate().take(tail_len) {
            let mut s0 = a[r];
            if s0 >= TWO_P { s0 -= TWO_P; }
            let mut s1 = a[r + n];
            if s1 >= TWO_P { s1 -= TWO_P; }
            let mut v = shoup_mul(s0 + s1, scale_std, scale_shoup);
            if v >= NTT_P { v -= NTT_P; }
            trow[hr] += v;
        }
        for (r, &hr) in h.iter().enumerate().skip(tail_len) {
            let mut v0 = shoup_mul(a[r], scale_std, scale_shoup);
            if v0 >= NTT_P { v0 -= NTT_P; }
            trow[hr] += v0;
        }
    }

    #[inline]
    pub fn exec_mont(&self, a: &mut [u64], invert: bool) {
        debug_assert_eq!(a.len(), self.n);
        for (i, &rev) in self.bitrev.iter().enumerate() {
            let r = rev as usize;
            if i < r {
                a.swap(i, r);
            }
        }
        let stages = if invert { &self.inv_stages } else { &self.fwd_stages };
        let mut len = 2usize;
        for twiddles in stages {
            let half = len >> 1;
            for chunk in a.chunks_exact_mut(len) {
                let (lo, hi) = chunk.split_at_mut(half);
                for k in 0..half {
                    let u = lo[k];
                    let v = mont_mul(hi[k], twiddles[k]);
                    lo[k] = ntt_add(u, v);
                    hi[k] = ntt_sub(u, v);
                }
            }
            len <<= 1;
        }
        if invert {
            let n_inv_m = self.n_inv_m;
            for x in a.iter_mut() {
                *x = mont_mul(*x, n_inv_m);
            }
        }
    }
}

/// Iterative radix-2 NTT in-place in Montgomery domain (`a` enters and exits in Montgomery form!).
pub fn ntt_mont_in_place(a: &mut [u64], invert: bool) {
    let plan = NttPlan::new(a.len());
    plan.exec_mont(a, invert);
}

/// Standard-domain wrapper around `NttPlan`.
pub fn ntt_in_place(a: &mut [u64], invert: bool) {
    let plan = NttPlan::new(a.len());
    for x in a.iter_mut() {
        *x = to_mont(*x);
    }
    plan.exec_mont(a, invert);
    for x in a.iter_mut() {
        *x = from_mont(*x);
    }
}

/// Reusable NTT buffer pool (ZERO kernel `mmap`/`munmap` page-fault storms across all heavy jobs!).
#[derive(Default)]
pub struct NttScratch {
    fa_flat: Vec<u64>,
    stripes_buf: Vec<u64>,
    inv_locs: Vec<Vec<u32>>,
}

#[inline(always)]
fn reduce_4p_to_p(mut v: u64) -> u64 {
    if v >= TWO_P {
        v -= TWO_P;
    }
    if v >= NTT_P {
        v -= NTT_P;
    }
    v
}

/// Exact in-place `M = 40` (`Z/8Z x Z/5Z` CRT!) 8-wide cache-line-tiled cyclic squaring!
/// Replaces `L_m = 128` (`872` muls/k) with length-8 NTT x 5-point cyclic squaring (~`100` muls/k = 8x faster!).
#[allow(clippy::needless_range_loop)]
fn square_m40_crt_stripe(fa_stripe: &mut [u64], stripe_len: usize, plan8: &NttPlan) {
    const W: usize = 8;
    debug_assert!(stripe_len.is_multiple_of(W));
    let mut crt_idx = [[0usize; 5]; 8];
    for (r8, row) in crt_idx.iter_mut().enumerate() {
        for (r5, slot) in row.iter_mut().enumerate() {
            *slot = (25 * r8 + 16 * r5) % 40;
        }
    }
    let (img_f, img_fs) = plan8.img_fwd;
    let (img_i, img_is) = plan8.img_inv;
    let tw2_f = &plan8.fwd_shoup[2]; // length 4
    let tw2_i = &plan8.inv_shoup[2]; // length 4

    let mut g = [[[0u64; W]; 5]; 8];
    let mut rel_k = 0usize;
    while rel_k < stripe_len {
        // 1. Gather `fa_stripe` into `g[r8][r5]` via CRT bijection
        for r8 in 0..8 {
            for r5 in 0..5 {
                let off = crt_idx[r8][r5] * stripe_len + rel_k;
                g[r8][r5].copy_from_slice(&fa_stripe[off..off + W]);
            }
        }
        // 2. Forward length-8 DIF NTT across `r8 = 0..8` for each `r5 = 0..5`
        for r5 in 0..5 {
            // Stage 2 (`half = 4`)
            for j in 0..4 {
                let (w, ws) = tw2_f[j];
                for t in 0..W {
                    let mut u = g[j][r5][t]; if u >= TWO_P { u -= TWO_P; }
                    let mut v = g[j + 4][r5][t]; if v >= TWO_P { v -= TWO_P; }
                    g[j][r5][t] = u + v;
                    g[j + 4][r5][t] = if j == 0 { u + TWO_P - v } else { shoup_mul(u + TWO_P - v, w, ws) };
                }
            }
            // Fused stages `1` + `0` (`len = 4`) on `0..4` and `4..8`
            for base in [0usize, 4usize] {
                for t in 0..W {
                    let mut a0 = g[base][r5][t]; if a0 >= TWO_P { a0 -= TWO_P; }
                    let mut a1 = g[base + 1][r5][t]; if a1 >= TWO_P { a1 -= TWO_P; }
                    let mut a2 = g[base + 2][r5][t]; if a2 >= TWO_P { a2 -= TWO_P; }
                    let mut a3 = g[base + 3][r5][t]; if a3 >= TWO_P { a3 -= TWO_P; }
                    let mut t0 = a0 + a2; if t0 >= TWO_P { t0 -= TWO_P; }
                    let mut t1 = a0 + TWO_P - a2; if t1 >= TWO_P { t1 -= TWO_P; }
                    let mut t2 = a1 + a3; if t2 >= TWO_P { t2 -= TWO_P; }
                    let t3 = shoup_mul(a1 + TWO_P - a3, img_f, img_fs);
                    g[base][r5][t] = t0 + t2;
                    g[base + 1][r5][t] = t0 + TWO_P - t2;
                    g[base + 2][r5][t] = t1 + t3;
                    g[base + 3][r5][t] = t1 + TWO_P - t3;
                }
            }
        }
        // 3. Exact 5-point cyclic squaring mod `Z^5 - 1` for each `k8 = 0..8` (introduces `R^{-1}`!)
        for gk in &mut g {
            for t in 0..W {
                let d0 = reduce_4p_to_p(gk[0][t]) as u128;
                let d1 = reduce_4p_to_p(gk[1][t]) as u128;
                let d2 = reduce_4p_to_p(gk[2][t]) as u128;
                let d3 = reduce_4p_to_p(gk[3][t]) as u128;
                let d4 = reduce_4p_to_p(gk[4][t]) as u128;
                // Each cross sum `2*(a*b + c*d) <= 4*P^2 < P * 2^64`, so `mont_reduce_lazy < 2*P`!
                // Each square `d*d < P^2`, so `mont_reduce_lazy < 2*P`; sum `< 4*P`!
                let c0 = d1 * d4 + d2 * d3;
                let c1 = d0 * d1 + d2 * d4;
                let c2 = d0 * d2 + d3 * d4;
                let c3 = d0 * d3 + d1 * d2;
                let c4 = d0 * d4 + d1 * d3;
                gk[0][t] = mont_reduce_lazy(d0 * d0) + mont_reduce_lazy(c0 + c0);
                gk[1][t] = mont_reduce_lazy(d3 * d3) + mont_reduce_lazy(c1 + c1);
                gk[2][t] = mont_reduce_lazy(d1 * d1) + mont_reduce_lazy(c2 + c2);
                gk[3][t] = mont_reduce_lazy(d4 * d4) + mont_reduce_lazy(c3 + c3);
                gk[4][t] = mont_reduce_lazy(d2 * d2) + mont_reduce_lazy(c4 + c4);
            }
        }
        // 4. Inverse length-8 DIT NTT across `k8 = 0..8` for each `r5 = 0..5`
        for r5 in 0..5 {
            for base in [0usize, 4usize] {
                for t in 0..W {
                    let mut b0 = g[base][r5][t]; if b0 >= TWO_P { b0 -= TWO_P; }
                    let mut b1 = g[base + 1][r5][t]; if b1 >= TWO_P { b1 -= TWO_P; }
                    let mut b2 = g[base + 2][r5][t]; if b2 >= TWO_P { b2 -= TWO_P; }
                    let mut b3 = g[base + 3][r5][t]; if b3 >= TWO_P { b3 -= TWO_P; }
                    let mut t0 = b0 + b1; if t0 >= TWO_P { t0 -= TWO_P; }
                    let mut t1 = b0 + TWO_P - b1; if t1 >= TWO_P { t1 -= TWO_P; }
                    let mut t2 = b2 + b3; if t2 >= TWO_P { t2 -= TWO_P; }
                    let t3 = shoup_mul(b2 + TWO_P - b3, img_i, img_is);
                    g[base][r5][t] = t0 + t2;
                    g[base + 1][r5][t] = t1 + t3;
                    g[base + 2][r5][t] = t0 + TWO_P - t2;
                    g[base + 3][r5][t] = t1 + TWO_P - t3;
                }
            }
            for j in 0..4 {
                let (w, ws) = tw2_i[j];
                for t in 0..W {
                    let mut u = g[j][r5][t]; if u >= TWO_P { u -= TWO_P; }
                    let v = if j == 0 {
                        let mut x = g[j + 4][r5][t]; if x >= TWO_P { x -= TWO_P; } x
                    } else {
                        shoup_mul(g[j + 4][r5][t], w, ws)
                    };
                    g[j][r5][t] = u + v;
                    g[j + 4][r5][t] = u + TWO_P - v;
                }
            }
        }
        // 5. Scatter back into `fa_stripe`
        for r8 in 0..8 {
            for r5 in 0..5 {
                let off = crt_idx[r8][r5] * stripe_len + rel_k;
                fa_stripe[off..off + W].copy_from_slice(&g[r8][r5]);
            }
        }
        rel_k += W;
    }
}

/// Exact in-place `M`-axis 8-wide cache-line-tiled Radix-4/2 Harvey/Shoup 2D-NTT squaring!
/// Supports direct cyclic length `L_m = M` when `m.is_power_of_two()` (zero padding, zero folding, 2.3x faster!).
fn square_m_axis_stripe_2d(
    fa_stripe: &mut [u64],
    m: usize,
    stripe_len: usize,
    plan_m: &NttPlan,
) {
    const W: usize = 8;
    let l_m = plan_m.n;
    if m == 40 && l_m == 8 {
        square_m40_crt_stripe(fa_stripe, stripe_len, plan_m);
        return;
    }
    debug_assert!(stripe_len.is_multiple_of(W));
    let mut buf = vec![[0u64; W]; l_m];
    let num_stages = plan_m.fwd_shoup.len();
    let top_half = l_m >> 1;
    let (img_f, img_fs) = plan_m.img_fwd;
    let (img_i, img_is) = plan_m.img_inv;
    let direct_cyclic = l_m == m;

    let mut rel_k = 0usize;
    while rel_k < stripe_len {
        let mut sr = num_stages;
        // 1. Fused load + zero-padded top DIF stage (`s = num_stages - 1`) whenever `m <= top_half`
        if m <= top_half && num_stages >= 1 {
            let top_tw = &plan_m.fwd_shoup[num_stages - 1];
            let (lo_half, hi_half) = buf.split_at_mut(top_half);
            // `j = 0`: twiddle == 1, ZERO multiplies!
            {
                let src = &fa_stripe[rel_k..rel_k + W];
                let lo = &mut lo_half[0];
                let hi = &mut hi_half[0];
                for t in 0..W {
                    let mut u = src[t]; if u >= TWO_P { u -= TWO_P; }
                    lo[t] = u;
                    hi[t] = u;
                }
            }
            for j in 1..m {
                let off = j * stripe_len + rel_k;
                let src = &fa_stripe[off..off + W];
                let (w, ws) = top_tw[j];
                let lo = &mut lo_half[j];
                let hi = &mut hi_half[j];
                for t in 0..W {
                    let mut u = src[t]; if u >= TWO_P { u -= TWO_P; }
                    lo[t] = u;
                    hi[t] = shoup_mul(u, w, ws);
                }
            }
            for j in m..top_half {
                lo_half[j] = [0u64; W];
                hi_half[j] = [0u64; W];
            }
            sr -= 1;
        } else {
            for (u, dst) in buf.iter_mut().enumerate().take(m) {
                let off = u * stripe_len + rel_k;
                dst.copy_from_slice(&fa_stripe[off..off + W]);
            }
            for dst in buf.iter_mut().skip(m) {
                *dst = [0u64; W];
            }
        }

        // 2. Remaining DIF stages in Radix-4 pairs down to `sr <= 2`
        while sr >= 4 {
            let s_hi = sr - 1;
            let q = 1usize << (s_hi - 1);
            let len = q << 2;
            let tws = &plan_m.fwd_r4[s_hi];
            for chunk in buf.chunks_exact_mut(len) {
                let (ab, cd) = chunk.split_at_mut(2 * q);
                let (c0, c1) = ab.split_at_mut(q);
                let (c2, c3) = cd.split_at_mut(q);
                // `k == 0`: w1 = w2 = w3 = 1 -> ONLY 1 mul (`img_f`) instead of 4!
                {
                    let (x0, x1, x2, x3) = (&mut c0[0], &mut c1[0], &mut c2[0], &mut c3[0]);
                    for t in 0..W {
                        let mut a0 = x0[t]; if a0 >= TWO_P { a0 -= TWO_P; }
                        let mut a1 = x1[t]; if a1 >= TWO_P { a1 -= TWO_P; }
                        let mut a2 = x2[t]; if a2 >= TWO_P { a2 -= TWO_P; }
                        let mut a3 = x3[t]; if a3 >= TWO_P { a3 -= TWO_P; }
                        let mut t0 = a0 + a2; if t0 >= TWO_P { t0 -= TWO_P; }
                        let mut t1 = a0 + TWO_P - a2; if t1 >= TWO_P { t1 -= TWO_P; }
                        let mut t2 = a1 + a3; if t2 >= TWO_P { t2 -= TWO_P; }
                        let t3 = shoup_mul(a1 + TWO_P - a3, img_f, img_fs);
                        x0[t] = t0 + t2;
                        x1[t] = t0 + TWO_P - t2;
                        x2[t] = t1 + t3;
                        x3[t] = t1 + TWO_P - t3;
                    }
                }
                for ((((x0, x1), x2), x3), &(w1, w1s, w2, w2s, w3, w3s)) in c0[1..]
                    .iter_mut()
                    .zip(c1[1..].iter_mut())
                    .zip(c2[1..].iter_mut())
                    .zip(c3[1..].iter_mut())
                    .zip(tws[1..].iter())
                {
                    for t in 0..W {
                        let mut a0 = x0[t]; if a0 >= TWO_P { a0 -= TWO_P; }
                        let mut a1 = x1[t]; if a1 >= TWO_P { a1 -= TWO_P; }
                        let mut a2 = x2[t]; if a2 >= TWO_P { a2 -= TWO_P; }
                        let mut a3 = x3[t]; if a3 >= TWO_P { a3 -= TWO_P; }
                        let mut t0 = a0 + a2; if t0 >= TWO_P { t0 -= TWO_P; }
                        let mut t1 = a0 + TWO_P - a2; if t1 >= TWO_P { t1 -= TWO_P; }
                        let mut t2 = a1 + a3; if t2 >= TWO_P { t2 -= TWO_P; }
                        let t3 = shoup_mul(a1 + TWO_P - a3, img_f, img_fs);
                        x0[t] = t0 + t2;
                        x1[t] = shoup_mul(t0 + TWO_P - t2, w2, w2s);
                        x2[t] = shoup_mul(t1 + t3, w1, w1s);
                        x3[t] = shoup_mul(t1 + TWO_P - t3, w3, w3s);
                    }
                }
            }
            sr -= 2;
        }
        if sr == 3 {
            let half = 4usize;
            let twiddles = &plan_m.fwd_shoup[2];
            for chunk in buf.as_chunks_mut::<8>().0 {
                let (lo, hi) = chunk.split_at_mut(half);
                for t in 0..W {
                    let mut u = lo[0][t]; if u >= TWO_P { u -= TWO_P; }
                    let mut v = hi[0][t]; if v >= TWO_P { v -= TWO_P; }
                    lo[0][t] = u + v;
                    hi[0][t] = u + TWO_P - v;
                }
                for ((a, b), &(w, ws)) in lo[1..].iter_mut().zip(hi[1..].iter_mut()).zip(twiddles[1..].iter()) {
                    for t in 0..W {
                        let mut u = a[t]; if u >= TWO_P { u -= TWO_P; }
                        let mut v = b[t]; if v >= TWO_P { v -= TWO_P; }
                        a[t] = u + v;
                        b[t] = shoup_mul(u + TWO_P - v, w, ws);
                    }
                }
            }
            sr = 2;
        }

        // 3. FUSED 4-POINT CORE (`DIF s=1,0` + `pointwise sqr` + `DIT s=0,1` ALL IN REGISTERS!)
        let mut s_inv = 0usize;
        if sr == 2 {
            for [x0, x1, x2, x3] in buf.as_chunks_mut::<4>().0 {
                for t in 0..W {
                    let mut a0 = x0[t]; if a0 >= TWO_P { a0 -= TWO_P; }
                    let mut a1 = x1[t]; if a1 >= TWO_P { a1 -= TWO_P; }
                    let mut a2 = x2[t]; if a2 >= TWO_P { a2 -= TWO_P; }
                    let mut a3 = x3[t]; if a3 >= TWO_P { a3 -= TWO_P; }
                    let mut t0 = a0 + a2; if t0 >= TWO_P { t0 -= TWO_P; }
                    let mut t1 = a0 + TWO_P - a2; if t1 >= TWO_P { t1 -= TWO_P; }
                    let mut t2 = a1 + a3; if t2 >= TWO_P { t2 -= TWO_P; }
                    let t3 = shoup_mul(a1 + TWO_P - a3, img_f, img_fs);
                    let mut f0 = t0 + t2; if f0 >= TWO_P { f0 -= TWO_P; }
                    let mut f1 = t0 + TWO_P - t2; if f1 >= TWO_P { f1 -= TWO_P; }
                    let mut f2 = t1 + t3; if f2 >= TWO_P { f2 -= TWO_P; }
                    let mut f3 = t1 + TWO_P - t3; if f3 >= TWO_P { f3 -= TWO_P; }
                    // Pointwise squares in [0, 2P)
                    let q0 = mont_reduce_lazy((f0 as u128) * (f0 as u128));
                    let q1 = mont_reduce_lazy((f1 as u128) * (f1 as u128));
                    let q2 = mont_reduce_lazy((f2 as u128) * (f2 as u128));
                    let q3 = mont_reduce_lazy((f3 as u128) * (f3 as u128));
                    // Fused DIT `s=0` + `s=1`
                    let mut r0 = q0 + q1; if r0 >= TWO_P { r0 -= TWO_P; }
                    let mut r1 = q0 + TWO_P - q1; if r1 >= TWO_P { r1 -= TWO_P; }
                    let mut r2 = q2 + q3; if r2 >= TWO_P { r2 -= TWO_P; }
                    let r3 = shoup_mul(q2 + TWO_P - q3, img_i, img_is);
                    x0[t] = r0 + r2;
                    x1[t] = r1 + r3;
                    x2[t] = r0 + TWO_P - r2;
                    x3[t] = r1 + TWO_P - r3;
                }
            }
            s_inv = 2;
        } else if sr == 1 {
            for [a, b] in buf.as_chunks_mut::<2>().0 {
                for t in 0..W {
                    let mut u = a[t]; if u >= TWO_P { u -= TWO_P; }
                    let mut v = b[t]; if v >= TWO_P { v -= TWO_P; }
                    let mut x0 = u + v; if x0 >= TWO_P { x0 -= TWO_P; }
                    let mut x1 = u + TWO_P - v; if x1 >= TWO_P { x1 -= TWO_P; }
                    let y0 = mont_reduce_lazy((x0 as u128) * (x0 as u128));
                    let y1 = mont_reduce_lazy((x1 as u128) * (x1 as u128));
                    a[t] = y0 + y1;
                    b[t] = y0 + TWO_P - y1;
                }
            }
            s_inv = 1;
        } else {
            for slot in &mut buf {
                for x in slot.iter_mut() {
                    let mut v = *x; if v >= TWO_P { v -= TWO_P; }
                    *x = mont_reduce_lazy((v as u128) * (v as u128));
                }
            }
        }

        // 4. Remaining DIT inverse stages in Radix-4 pairs
        while s_inv + 2 <= num_stages {
            let s_hi = s_inv + 1;
            let q = 1usize << (s_hi - 1);
            let len = q << 2;
            let tws = &plan_m.inv_r4[s_hi];
            for chunk in buf.chunks_exact_mut(len) {
                let (ab, cd) = chunk.split_at_mut(2 * q);
                let (c0, c1) = ab.split_at_mut(q);
                let (c2, c3) = cd.split_at_mut(q);
                // `k == 0`: w1 = w2 = w3 = 1 -> ONLY 1 mul (`img_i`) instead of 4!
                {
                    let (x0, x1, x2, x3) = (&mut c0[0], &mut c1[0], &mut c2[0], &mut c3[0]);
                    for t in 0..W {
                        let mut b0 = x0[t]; if b0 >= TWO_P { b0 -= TWO_P; }
                        let mut b1 = x1[t]; if b1 >= TWO_P { b1 -= TWO_P; }
                        let mut b2 = x2[t]; if b2 >= TWO_P { b2 -= TWO_P; }
                        let mut b3 = x3[t]; if b3 >= TWO_P { b3 -= TWO_P; }
                        let mut t0 = b0 + b1; if t0 >= TWO_P { t0 -= TWO_P; }
                        let mut t1 = b0 + TWO_P - b1; if t1 >= TWO_P { t1 -= TWO_P; }
                        let mut t2 = b2 + b3; if t2 >= TWO_P { t2 -= TWO_P; }
                        let t3 = shoup_mul(b2 + TWO_P - b3, img_i, img_is);
                        x0[t] = t0 + t2;
                        x1[t] = t1 + t3;
                        x2[t] = t0 + TWO_P - t2;
                        x3[t] = t1 + TWO_P - t3;
                    }
                }
                for ((((x0, x1), x2), x3), &(w1, w1s, w2, w2s, w3, w3s)) in c0[1..]
                    .iter_mut()
                    .zip(c1[1..].iter_mut())
                    .zip(c2[1..].iter_mut())
                    .zip(c3[1..].iter_mut())
                    .zip(tws[1..].iter())
                {
                    for t in 0..W {
                        let mut b0 = x0[t]; if b0 >= TWO_P { b0 -= TWO_P; }
                        let b1 = shoup_mul(x1[t], w2, w2s);
                        let b2 = shoup_mul(x2[t], w1, w1s);
                        let b3 = shoup_mul(x3[t], w3, w3s);
                        let mut t0 = b0 + b1; if t0 >= TWO_P { t0 -= TWO_P; }
                        let mut t1 = b0 + TWO_P - b1; if t1 >= TWO_P { t1 -= TWO_P; }
                        let mut t2 = b2 + b3; if t2 >= TWO_P { t2 -= TWO_P; }
                        let t3 = shoup_mul(b2 + TWO_P - b3, img_i, img_is);
                        x0[t] = t0 + t2;
                        x1[t] = t1 + t3;
                        x2[t] = t0 + TWO_P - t2;
                        x3[t] = t1 + TWO_P - t3;
                    }
                }
            }
            s_inv += 2;
        }
        if s_inv < num_stages {
            let half = 1usize << s_inv;
            let len = half << 1;
            let twiddles = &plan_m.inv_shoup[s_inv];
            for chunk in buf.chunks_exact_mut(len) {
                let (lo, hi) = chunk.split_at_mut(half);
                for t in 0..W {
                    let mut u = lo[0][t]; if u >= TWO_P { u -= TWO_P; }
                    let mut v = hi[0][t]; if v >= TWO_P { v -= TWO_P; }
                    lo[0][t] = u + v;
                    hi[0][t] = u + TWO_P - v;
                }
                for ((a, b), &(w, ws)) in lo[1..].iter_mut().zip(hi[1..].iter_mut()).zip(twiddles[1..].iter()) {
                    for t in 0..W {
                        let mut u = a[t]; if u >= TWO_P { u -= TWO_P; }
                        let v = shoup_mul(b[t], w, ws);
                        a[t] = u + v;
                        b[t] = u + TWO_P - v;
                    }
                }
            }
        }

        // 5. Write back `P(Y)^2 mod (Y^m - 1)` directly into `fa_stripe`
        if direct_cyclic {
            for (s, row) in buf.iter().enumerate().take(m) {
                let off = s * stripe_len + rel_k;
                fa_stripe[off..off + W].copy_from_slice(row);
            }
        } else {
            for s in 0..(m - 1) {
                let off = s * stripe_len + rel_k;
                let out = &mut fa_stripe[off..off + W];
                let lo = &buf[s];
                let hi = &buf[s + m];
                for t in 0..W {
                    let mut a = lo[t]; if a >= TWO_P { a -= TWO_P; }
                    let mut b = hi[t]; if b >= TWO_P { b -= TWO_P; }
                    out[t] = a + b;
                }
            }
            let s = m - 1;
            let off = s * stripe_len + rel_k;
            fa_stripe[off..off + W].copy_from_slice(&buf[s]);
        }

        rel_k += W;
    }
}

/// Exact whole-group `M x M` joint table `table[s][c] = #{(i, j) in (Z/N)^2 : (h(i)+h(j)) mod M == s, h((i+j) mod N) == c}`
/// computed bit-identically over all `N^2` ordered pairs via exact 64-bit Harvey/Shoup 2D NTT
/// modulo `P_NTT = 29 * 2^57 + 1` with zero per-job `mmap`/`munmap` allocations!
pub fn exact_additive_joint_table_ntt_2d(
    h: &[usize],
    m: usize,
    plan_group: &NttPlan,
    scratch: &mut NttScratch,
    inner_threads: usize,
) -> (Vec<Vec<u64>>, Vec<u64>, Vec<u64>) {
    let n = h.len();
    assert!(n >= 2 && m >= 2);
    if scratch.inv_locs.len() < m {
        scratch.inv_locs.resize_with(m, Vec::new);
    }
    for v in scratch.inv_locs.iter_mut().take(m) {
        v.clear();
    }
    let mut sizes = vec![0u64; m];
    for (i, &lbl) in h.iter().enumerate() {
        assert!(lbl < m);
        sizes[lbl] += 1;
        scratch.inv_locs[lbl].push(i as u32);
    }
    let l_ntt = plan_group.n;
    assert!(l_ntt >= n && l_ntt.is_power_of_two());
    // Direct cyclic length `M` for power-of-2 `M` (`16, 32, 64` -> 2.3x faster!),
    // `Z/8Z x Z/5Z` CRT for `M = 40` (`8x` faster!), else zero-padded `next_pow2(2M - 1)`.
    let (l_m, m_scale_inv) = if m.is_power_of_two() {
        (m, ntt_pow(m as u64, NTT_P - 2))
    } else if m == 40 {
        (8, ntt_pow(8, NTT_P - 2))
    } else {
        let lm = (2 * m - 1).next_power_of_two();
        (lm, ntt_pow(lm as u64, NTT_P - 2))
    };
    let plan_m = NttPlan::new(l_m);
    // Cancel `(L_ntt * m_scale)` AND the `R^{-1}` factor from `mont_reduce_lazy(x*x)` in ONE Shoup multiply!
    let scale_std = ntt_mul(ntt_mul(plan_group.n_inv_std, m_scale_inv), MONT_R1);
    let scale_shoup = shoup_precomp(scale_std);

    let total_len = m * l_ntt;
    if scratch.fa_flat.len() < total_len {
        scratch.fa_flat.resize(total_len, 0);
    }

    let mut table = vec![vec![0u64; m]; m];

    if inner_threads <= 1 {
        // Step 1: Forward X-axis sparse-indicator Harvey DIF NTT
        for u in 0..m {
            let row = &mut scratch.fa_flat[u * l_ntt..(u + 1) * l_ntt];
            plan_group.exec_dif_fwd_indicator(row, &scratch.inv_locs[u]);
        }
        // Step 2: In-place M-axis 2D-NTT squaring across all `l_ntt` frequencies
        square_m_axis_stripe_2d(&mut scratch.fa_flat[..total_len], m, l_ntt, &plan_m);
        // Step 3: Inverse X-axis Harvey DIT NTT (fused `R * (L_ntt * L_m)^{-1}` scaling + fold mod N!)
        for (s_sum, trow) in table.iter_mut().enumerate() {
            let row = &mut scratch.fa_flat[s_sum * l_ntt..(s_sum + 1) * l_ntt];
            plan_group.exec_dit_inv_and_fold(row, scale_std, scale_shoup, h, trow);
        }
    } else {
        let workers = inner_threads.min(m.max(1));
        let rows_per_w = m.div_ceil(workers);
        // Step 1: Parallel forward X-axis sparse-indicator Harvey DIF NTT
        {
            let inv_locs_ref = &scratch.inv_locs[..m];
            let fa_slice = &mut scratch.fa_flat[..total_len];
            thread::scope(|s| {
                for (c_idx, chunk) in fa_slice.chunks_mut(rows_per_w * l_ntt).enumerate() {
                    let u_base = c_idx * rows_per_w;
                    s.spawn(move || {
                        for (off, row) in chunk.chunks_exact_mut(l_ntt).enumerate() {
                            let u = u_base + off;
                            plan_group.exec_dif_fwd_indicator(row, &inv_locs_ref[u]);
                        }
                    });
                }
            });
        }

        // Step 2: Parallel M-axis 2D-NTT squaring using PERSISTENT `scratch.stripes_buf` (ZERO mmap/munmap!)
        {
            let k_workers = inner_threads.min(l_ntt / 8);
            let k_chunks_8 = (l_ntt / 8).div_ceil(k_workers);
            let stripe_max = k_chunks_8 * 8;
            let strip_stride = m * stripe_max;
            let stripes_total = k_workers * strip_stride;
            if scratch.stripes_buf.len() < stripes_total {
                scratch.stripes_buf.resize(stripes_total, 0);
            }
            let fa_ref: &[u64] = &scratch.fa_flat[..total_len];
            let plan_m_ref = &plan_m;
            let stripes_slice = &mut scratch.stripes_buf[..stripes_total];

            thread::scope(|s| {
                for (w_idx, w_buf) in stripes_slice.chunks_exact_mut(strip_stride).enumerate() {
                    let k0 = w_idx * stripe_max;
                    let k1 = (k0 + stripe_max).min(l_ntt);
                    if k0 >= k1 {
                        continue;
                    }
                    let s_len = k1 - k0;
                    s.spawn(move || {
                        let local = &mut w_buf[..m * s_len];
                        for u in 0..m {
                            local[u * s_len..(u + 1) * s_len]
                                .copy_from_slice(&fa_ref[u * l_ntt + k0..u * l_ntt + k1]);
                        }
                        square_m_axis_stripe_2d(local, m, s_len, plan_m_ref);
                    });
                }
            });

            // Step 3 FUSED: Assemble each `s_sum` row from `stripes_buf`, run Harvey DIT inverse X-NTT + fold!
            let stripes_ref = &scratch.stripes_buf[..stripes_total];
            let fa_slice = &mut scratch.fa_flat[..total_len];
            thread::scope(|s| {
                for ((c_idx, chunk), tab_chunk) in fa_slice
                    .chunks_mut(rows_per_w * l_ntt)
                    .enumerate()
                    .zip(table.chunks_mut(rows_per_w))
                {
                    let s_base = c_idx * rows_per_w;
                    s.spawn(move || {
                        for ((off, row), trow) in chunk
                            .chunks_exact_mut(l_ntt)
                            .enumerate()
                            .zip(tab_chunk.iter_mut())
                        {
                            let s_sum = s_base + off;
                            for w_idx in 0..k_workers {
                                let k0 = w_idx * stripe_max;
                                let k1 = (k0 + stripe_max).min(l_ntt);
                                if k0 >= k1 {
                                    continue;
                                }
                                let s_len = k1 - k0;
                                let src_base = w_idx * strip_stride + s_sum * s_len;
                                row[k0..k1].copy_from_slice(&stripes_ref[src_base..src_base + s_len]);
                            }
                            plan_group.exec_dit_inv_and_fold(row, scale_std, scale_shoup, h, trow);
                        }
                    });
                }
            });
        }
    }

    // Exact wrap-around correction when `n < l_ntt < 2 * n - 1` (tiny `O((2n - l_ntt)^2)` triangle):
    if 2 * n - 1 > l_ntt {
        let w_start = l_ntt + 1 - n;
        for i in w_start..n {
            let hi = h[i];
            if 2 * i >= l_ntt {
                let s = (hi + hi) % m;
                table[s][h[2 * i - l_ntt]] -= 1;
                table[s][h[2 * i - n]] += 1;
            }
            let j_start = (l_ntt - i).max(i + 1);
            for j in j_start..n {
                let s = (hi + h[j]) % m;
                table[s][h[i + j - l_ntt]] -= 2;
                table[s][h[i + j - n]] += 2;
            }
        }
    }

    let mut den = vec![0u64; m];
    for s_sum in 0..m {
        let mut d_s = 0u64;
        for u_i in 0..m {
            let v_i = (s_sum + m - u_i) % m;
            d_s += sizes[u_i] * sizes[v_i];
        }
        let row_sum: u64 = table[s_sum].iter().sum();
        assert_eq!(row_sum, d_s, "NTT marginal mismatch at s={s_sum}: {row_sum} != {d_s}");
        den[s_sum] = d_s;
    }
    let total_pairs: u64 = den.iter().sum();
    assert_eq!(total_pairs, (n as u64) * (n as u64), "total pair count mismatch");
    (table, den, sizes)
}

/// Single-threaded 2D-NTT wrapper accepting reusable `NttScratch`.
pub fn exact_additive_joint_table_ntt_with_scratch(
    h: &[usize],
    m: usize,
    plan_group: &NttPlan,
    scratch: &mut NttScratch,
) -> (Vec<Vec<u64>>, Vec<u64>, Vec<u64>) {
    exact_additive_joint_table_ntt_2d(h, m, plan_group, scratch, 1)
}

/// Exact `O(M^2)` integer closed-form whole-group `M x M` joint table for
/// `PlantedDlogIntervalPosCtrl` (`h[i] = floor(M * i / N)`), bit-identical to `N^2` enumeration!
pub fn exact_planted_dlog_interval_joint_table(
    n: usize,
    m: usize,
) -> (Vec<Vec<u64>>, Vec<u64>, Vec<u64>) {
    assert!(n >= 2 && m >= 2 && m <= n);
    let mut lo = vec![0u64; m + 1];
    let n128 = n as u128;
    let m128 = m as u128;
    for (u, slot) in lo.iter_mut().enumerate().take(m + 1) {
        *slot = ((u as u128 * n128).div_ceil(m128)) as u64;
    }
    lo[0] = 0;
    lo[m] = n as u64;
    let sizes: Vec<u64> = (0..m).map(|u| lo[u + 1] - lo[u]).collect();
    assert!(sizes.iter().all(|&s| s > 0));

    // Exact sum of trapezoid multiplicity of `i + j` for `i in [a, a+la), j in [c, c+lc)` over `k in [l, r]`
    let trap_sum = |s0: u64, la: u64, lc: u64, l: u64, r: u64| -> u64 {
        let s1 = s0 + la + lc - 2;
        if r < s0 || l > s1 {
            return 0;
        }
        let m_lo = la.min(lc);
        let m_hi = la.max(lc);
        let mut total = 0u128;

        // 1. Rising ramp [s0, s0 + m_lo - 1]: mult(k) = (k - s0) + 1
        let r1_lo = l.max(s0);
        let r1_hi = r.min(s0 + m_lo - 1);
        if r1_lo <= r1_hi {
            let cnt = (r1_hi - r1_lo + 1) as u128;
            let v0 = (r1_lo - s0 + 1) as u128;
            let v1 = (r1_hi - s0 + 1) as u128;
            total += cnt * (v0 + v1) / 2;
        }
        // 2. Flat plateau [s0 + m_lo, s0 + m_hi - 1]: mult(k) = m_lo
        if m_hi > m_lo {
            let p_lo = l.max(s0 + m_lo);
            let p_hi = r.min(s0 + m_hi - 1);
            if p_lo <= p_hi {
                total += ((p_hi - p_lo + 1) as u128) * (m_lo as u128);
            }
        }
        // 3. Falling ramp [s0 + m_hi, s1]: mult(k) = (s1 - k) + 1
        let f_lo = l.max(s0 + m_hi);
        let f_hi = r.min(s1);
        if f_lo <= f_hi {
            let cnt = (f_hi - f_lo + 1) as u128;
            let v0 = (s1 - f_lo + 1) as u128;
            let v1 = (s1 - f_hi + 1) as u128;
            total += cnt * (v0 + v1) / 2;
        }
        total as u64
    };

    let n64 = n as u64;
    let bucket_of = |x: u64| -> usize { ((x as u128 * m128) / n128) as usize };

    let mut table = vec![vec![0u64; m]; m];
    for u in 0..m {
        let a = lo[u];
        let la = sizes[u];
        for v in u..m {
            let c = lo[v];
            let lc = sizes[v];
            let mult_pair = if u == v { 1u64 } else { 2u64 };
            let s_sum = (u + v) % m;
            let s0 = a + c;
            let s1 = s0 + la + lc - 2;
            let trow = &mut table[s_sum];

            // Unwrapped piece: [s0, min(s1, n - 1)]
            if s0 < n64 {
                let u_hi = s1.min(n64 - 1);
                let t0 = bucket_of(s0);
                let t1 = bucket_of(u_hi);
                for t in t0..=t1 {
                    let cnt = trap_sum(s0, la, lc, lo[t], lo[t + 1] - 1);
                    trow[t] += mult_pair * cnt;
                }
            }
            // Wrapped piece: [max(s0, n), s1] -> mod n in [max(s0, n) - n, s1 - n]
            if s1 >= n64 {
                let w_lo = s0.max(n64) - n64;
                let w_hi = s1 - n64;
                let t0 = bucket_of(w_lo);
                let t1 = bucket_of(w_hi);
                for t in t0..=t1 {
                    let cnt = trap_sum(s0, la, lc, lo[t] + n64, lo[t + 1] - 1 + n64);
                    trow[t] += mult_pair * cnt;
                }
            }
        }
    }

    let mut den = vec![0u64; m];
    for s_sum in 0..m {
        let mut d_s = 0u64;
        for u_i in 0..m {
            let v_i = (s_sum + m - u_i) % m;
            d_s += sizes[u_i] * sizes[v_i];
        }
        let row_sum: u64 = table[s_sum].iter().sum();
        assert_eq!(row_sum, d_s, "planted analytical marginal mismatch at s={s_sum}");
        den[s_sum] = d_s;
    }
    let total_pairs: u64 = den.iter().sum();
    assert_eq!(total_pairs, n64 * n64);
    (table, den, sizes)
}

/// Exact ring-quotient table projection `Z/M_big Z -> Z/M_small Z` when `m_small | m_big`
/// and `h_small(P) == h_big(P) % m_small` identically for every point `P`!
pub fn fold_quotient_joint_table(
    big_table: &[Vec<u64>],
    big_sizes: &[u64],
    m_small: usize,
) -> (Vec<Vec<u64>>, Vec<u64>, Vec<u64>) {
    let m_big = big_sizes.len();
    assert!(m_big.is_multiple_of(m_small));
    let mut table = vec![vec![0u64; m_small]; m_small];
    let mut sizes = vec![0u64; m_small];
    for (u, &sz) in big_sizes.iter().enumerate() {
        sizes[u % m_small] += sz;
    }
    for (s_big, row) in big_table.iter().enumerate() {
        let s_sm = s_big % m_small;
        for (c_big, &cnt) in row.iter().enumerate() {
            table[s_sm][c_big % m_small] += cnt;
        }
    }
    let den: Vec<u64> = table.iter().map(|r| r.iter().sum()).collect();
    (table, den, sizes)
}

pub fn exact_additive_joint_table_ntt(h: &[usize], m: usize) -> (Vec<Vec<u64>>, Vec<u64>, Vec<u64>) {
    let l_ntt = optimal_ntt_len(h.len());
    let plan = NttPlan::new(l_ntt);
    let mut scratch = NttScratch::default();
    exact_additive_joint_table_ntt_with_scratch(h, m, &plan, &mut scratch)
}

/// Independent `O(N^2)` direct pair enumeration for `12b` and `13b` exactness anchor verification.
pub fn direct_additive_joint_table(h: &[usize], m: usize) -> Vec<Vec<u64>> {
    let n = h.len();
    let mut table = vec![vec![0u64; m]; m];
    for i in 0..n {
        let hi = h[i];
        for j in 0..n {
            let s = (hi + h[j]) % m;
            let idx = if i + j >= n { i + j - n } else { i + j };
            table[s][h[idx]] += 1;
        }
    }
    table
}

/// Direct `O((N - 1)^2)` non-identity `(E(F_p)^#)^2` Stage-0 cross-check (`i >= 1, j >= 1`).
pub fn non_identity_additive_joint_table_from_full(
    full_table: &[Vec<u64>],
    h: &[usize],
    m: usize,
) -> (Vec<Vec<u64>>, Vec<u64>) {
    let n = h.len();
    let mut table = full_table.to_vec();
    let h0 = h[0];
    // Subtract (0, 0) once and (0, j), (j, 0) for j = 1..n-1:
    table[(h0 + h0) % m][h0] -= 1;
    for &hj in h.iter().skip(1) {
        let s = (h0 + hj) % m;
        table[s][hj] -= 2;
    }
    let den: Vec<u64> = table.iter().map(|r| r.iter().sum()).collect();
    let tot: u64 = den.iter().sum();
    assert_eq!(tot, ((n - 1) as u64) * ((n - 1) as u64));
    (table, den)
}

#[derive(Clone, Debug)]
pub struct KernelStats {
    pub m_eff: usize,
    pub m_delta_d0: f64,
    pub g_d0: f64,
    pub w_d0: f64,
    pub m_delta_max: f64,
    pub m_delta_winner: f64,
    pub g: f64,
    pub winner_offset: usize,
    pub winner_combiner_bucket: usize,
    pub winner_target_bucket: usize,
    pub w: f64,
    pub q_min: f64,
    pub p_min: f64,
    pub g_cs: f64,
    pub v_unif: f64,
    pub w_cond: f64,
}

/// Compute exact O2 agreement-kernel metrics from `(table[s][c], den[s], sizes[c])`.
/// Automatically performs `M_eff` non-empty bucket reduction (`RT-20260803-be45a8` / `[D]` H6).
pub fn compute_kernel_stats(table: &[Vec<u64>], den: &[u64], sizes: &[u64]) -> KernelStats {
    let m = den.len();
    assert!(m >= 2);
    assert!(den.iter().all(|&d| d > 0), "empty combiner bucket in compute_kernel_stats");
    let tot_pairs = den.iter().sum::<u64>() as f64;
    let tot_pts = sizes.iter().sum::<u64>().max(1) as f64;

    let q: Vec<f64> = den.iter().map(|&d| (d as f64) / tot_pairs).collect();
    let q_min = q.iter().copied().fold(f64::INFINITY, f64::min);
    let p_min = sizes
        .iter()
        .map(|&s| (s as f64) / tot_pts)
        .fold(f64::INFINITY, f64::min);

    let mut pi = vec![vec![0.0f64; m]; m];
    let mut w_cond = 0.0f64;
    for s in 0..m {
        let d_f = den[s] as f64;
        let mut sq_sum = 0.0f64;
        for c in 0..m {
            let p_sc = (table[s][c] as f64) / d_f;
            pi[s][c] = p_sc;
            sq_sum += p_sc * p_sc;
        }
        w_cond += q[s] * ((m as f64) * sq_sum - 1.0);
    }

    let eval_offset = |d: usize| -> (f64, f64, usize, f64, f64, f64) {
        let mut delta = 0.0f64;
        let mut max_pi = -1.0f64;
        let mut best_s = 0usize;
        for s in 0..m {
            let c = (s + d) % m;
            let rate = pi[s][c];
            delta += q[s] * rate;
            if rate > max_pi {
                max_pi = rate;
                best_s = s;
            }
        }
        let w = if delta > 0.0 {
            let mut acc = 0.0f64;
            for s in 0..m {
                let c = (s + d) % m;
                let rel = pi[s][c] / delta - 1.0;
                acc += q[s] * rel * rel;
            }
            acc
        } else {
            0.0
        };
        let mut v_u = 0.0f64;
        for s in 0..m {
            let c = (s + d) % m;
            let diff = (m as f64) * pi[s][c] - 1.0;
            v_u += q[s] * diff * diff;
        }
        let m_delta = (m as f64) * delta;
        let g_val = (m as f64) * max_pi;
        let g_cs = m_delta * (1.0 + (w / q_min).sqrt());
        assert!(
            g_val <= g_cs + 1e-10,
            "Cauchy-Schwarz bound violated: G={g_val} > G_CS={g_cs}"
        );
        if delta > 0.0 {
            let pyth = (m_delta - 1.0) * (m_delta - 1.0) + (m_delta * m_delta) * w;
            assert!(
                (v_u - pyth).abs() <= 1e-7 * (1.0 + v_u),
                "Pythagorean decomposition mismatch: v_u={v_u} vs pyth={pyth}"
            );
        }
        (m_delta, g_val, best_s, w, g_cs, v_u)
    };

    let (m_delta_d0, g_d0, _, w_d0, _, _) = eval_offset(0);
    let mut m_delta_max = 0.0f64;
    let mut best_g = -1.0f64;
    let mut winner_offset = 0usize;
    let mut winner_s = 0usize;
    let mut m_delta_winner = 0.0f64;
    let mut w_winner = 0.0f64;
    let mut g_cs_winner = 0.0f64;
    let mut v_unif_winner = 0.0f64;

    for d in 0..m {
        let (md, gv, bs, wv, gcs, vu) = eval_offset(d);
        if md > m_delta_max {
            m_delta_max = md;
        }
        if gv > best_g {
            best_g = gv;
            winner_offset = d;
            winner_s = bs;
            m_delta_winner = md;
            w_winner = wv;
            g_cs_winner = gcs;
            v_unif_winner = vu;
        }
    }

    KernelStats {
        m_eff: m,
        m_delta_d0,
        g_d0,
        w_d0,
        m_delta_max,
        m_delta_winner,
        g: best_g,
        winner_offset,
        winner_combiner_bucket: winner_s,
        winner_target_bucket: (winner_s + winner_offset) % m,
        w: w_winner,
        q_min,
        p_min,
        g_cs: g_cs_winner,
        v_unif: v_unif_winner,
        w_cond,
    }
}

// ---------------- Empirical Quasigroup & Pairwise MLE Combiner ----------------

#[derive(Clone, Debug)]
pub struct QuasigroupMleStats {
    pub exact_whole_group: bool,
    pub total_pairs_evaluated: u64,
    pub m_delta_mle: f64,
    pub g_mle: f64,
    pub w_mle: f64,
    pub m_delta_quasi: f64,
    pub g_quasi: f64,
    pub w_quasi: f64,
}

/// Evaluate an arbitrary combining rule `f[u][v] -> c` against the `M x M x M` joint tensor `cnt[u][v][c]`.
fn stats_for_combiner_rule(cnt: &[Vec<Vec<u64>>], f: &[Vec<usize>], m: usize) -> (f64, f64, f64) {
    let mut num_c = vec![0u64; m];
    let mut den_c = vec![0u64; m];
    let mut total = 0u64;
    for u in 0..m {
        for v in 0..m {
            let cell_tot: u64 = cnt[u][v].iter().sum();
            let c = f[u][v];
            den_c[c] += cell_tot;
            num_c[c] += cnt[u][v][c];
            total += cell_tot;
        }
    }
    let tot_f = total as f64;
    let mut delta = 0.0f64;
    let mut max_pi = 0.0f64;
    let mut q = vec![0.0f64; m];
    let mut pi = vec![0.0f64; m];
    for c in 0..m {
        if den_c[c] > 0 {
            q[c] = (den_c[c] as f64) / tot_f;
            pi[c] = (num_c[c] as f64) / (den_c[c] as f64);
            delta += q[c] * pi[c];
            if pi[c] > max_pi {
                max_pi = pi[c];
            }
        }
    }
    let mut w = 0.0f64;
    if delta > 0.0 {
        for c in 0..m {
            if den_c[c] > 0 {
                let rel = pi[c] / delta - 1.0;
                w += q[c] * rel * rel;
            }
        }
    }
    ((m as f64) * delta, (m as f64) * max_pi, w)
}

fn verify_latin_square(f: &[Vec<usize>], m: usize) {
    for row in f.iter().take(m) {
        let mut seen = vec![false; m];
        for &c in row.iter().take(m) {
            assert!(c < m && !seen[c], "row Latin square violation");
            seen[c] = true;
        }
    }
    for v in 0..m {
        let mut seen = vec![false; m];
        for row in f.iter().take(m) {
            let c = row[v];
            assert!(c < m && !seen[c], "column Latin square violation");
            seen[c] = true;
        }
    }
}

/// Compute `M x M x M` joint tensor (exact via Parseval NTT for `N <= 66000` and `M <= 40`,
/// or `n_samples = 2_000_000` uniform independent pairs for larger `(N, M)`), then evaluate
/// both unconstrained pairwise MLE `f*(u, v) = argmax_c Pr(c | u, v)` and Kempe-chain
/// Latin-square quasigroup optimization `f_quasi`.
pub fn evaluate_quasigroup_and_mle(
    h: &[usize],
    m: usize,
    winner_offset: usize,
    seed: u64,
    n_samples_large: usize,
) -> QuasigroupMleStats {
    let n = h.len();
    let exact = n <= 66_000 && m <= 40;
    let mut cnt = vec![vec![vec![0u64; m]; m]; m];
    let mut eval_cnt: Option<Vec<Vec<Vec<u64>>>> = None;

    let total_pairs: u64 = if exact {
        // Exact Parseval NTT over Z / NTT_P Z in Montgomery domain: only 2*M forward NTTs!
        let l_ntt = (2 * n - 1).next_power_of_two();
        let plan = NttPlan::new(l_ntt);
        let l_inv_m = to_mont(ntt_pow(l_ntt as u64, NTT_P - 2));
        let one_m = to_mont(1);
        let mut fa = vec![vec![0u64; l_ntt]; m];
        let mut fb = vec![vec![0u64; l_ntt]; m];
        for (r, &c) in h.iter().enumerate() {
            fa[c][r] = one_m;
            let idx1 = if r == 0 { 0 } else { l_ntt - r };
            fb[c][idx1] = ntt_add(fb[c][idx1], one_m);
            if r + n < l_ntt {
                let idx2 = l_ntt - (r + n);
                fb[c][idx2] = ntt_add(fb[c][idx2], one_m);
            }
        }
        let plan_ref = &plan;
        thread::scope(|s| {
            s.spawn(|| {
                for row in &mut fa {
                    plan_ref.exec_mont(row, false);
                }
            });
            s.spawn(|| {
                for row in &mut fb {
                    plan_ref.exec_mont(row, false);
                }
            });
        });

        let fa_ref = &fa;
        let fb_ref = &fb;
        thread::scope(|s| {
            for (u, cnt_u) in cnt.iter_mut().enumerate() {
                s.spawn(move || {
                    let fau = &fa_ref[u];
                    let mut prod_uv = vec![0u64; l_ntt];
                    for (v_off, cell_uv) in cnt_u.iter_mut().skip(u).enumerate() {
                        let v = u + v_off;
                        let fav = &fa_ref[v];
                        for k in 0..l_ntt {
                            prod_uv[k] = mont_mul(fau[k], fav[k]);
                        }
                        for (c, out_slot) in cell_uv.iter_mut().enumerate() {
                            let fbc = &fb_ref[c];
                            let mut acc = 0u64;
                            for (p_ch, b_ch) in prod_uv.as_chunks::<4>().0.iter().zip(fbc.as_chunks::<4>().0.iter()) {
                                let sum4 = (p_ch[0] as u128) * (b_ch[0] as u128)
                                    + (p_ch[1] as u128) * (b_ch[1] as u128)
                                    + (p_ch[2] as u128) * (b_ch[2] as u128)
                                    + (p_ch[3] as u128) * (b_ch[3] as u128);
                                acc = ntt_add(acc, mont_reduce(sum4));
                            }
                            *out_slot = from_mont(mont_mul(acc, l_inv_m));
                        }
                    }
                });
            }
        });
        // Symmetrize `cnt[v][u][c] = cnt[u][v][c]` since `i + j == j + i (mod N)`.
        for u in 0..m {
            let (head, tail) = cnt.split_at_mut(u + 1);
            let row_u = &head[u];
            for (v_off, row_v) in tail.iter_mut().enumerate() {
                let v = u + 1 + v_off;
                row_v[u].copy_from_slice(&row_u[v]);
            }
        }
        (n as u64) * (n as u64)
    } else {
        // Fit `f_mle` and `f_quasi` on `n_samples_large` training pairs, and evaluate out-of-sample
        // on an independent `n_samples_large` held-out test draw so sparse `M^3` Poisson noise
        // cannot manufacture spurious in-sample overfitting gain!
        let mut rng = SplitMix64::new(seed);
        let n64 = n as u64;
        for _ in 0..n_samples_large {
            let i = rng.next_bounded(n64) as usize;
            let j = rng.next_bounded(n64) as usize;
            let r = if i + j >= n { i + j - n } else { i + j };
            cnt[h[i]][h[j]][h[r]] += 1;
        }
        let mut held_out = vec![vec![vec![0u64; m]; m]; m];
        for _ in 0..n_samples_large {
            let i = rng.next_bounded(n64) as usize;
            let j = rng.next_bounded(n64) as usize;
            let r = if i + j >= n { i + j - n } else { i + j };
            held_out[h[i]][h[j]][h[r]] += 1;
        }
        eval_cnt = Some(held_out);
        n_samples_large as u64
    };

    // 1. Unconstrained pairwise MLE `f*(u, v) = argmax_c cnt[u][v][c]` (upper-bounds all combiners!)
    let mut f_mle = vec![vec![0usize; m]; m];
    for u in 0..m {
        for v in 0..m {
            let mut best_c = (u + v + winner_offset) % m;
            let mut best_val = cnt[u][v][best_c];
            for (c, &val) in cnt[u][v].iter().enumerate() {
                if val > best_val {
                    best_val = val;
                    best_c = c;
                }
            }
            f_mle[u][v] = best_c;
        }
    }
    let target_tensor = eval_cnt.as_deref().unwrap_or(&cnt);
    let (m_delta_mle, g_mle, w_mle) = stats_for_combiner_rule(target_tensor, &f_mle, m);

    // 2. Quasigroup (Latin square) optimization via Kempe-chain row-pair 2-cycle swaps
    let mut f_quasi: Vec<Vec<usize>> = (0..m)
        .map(|u| (0..m).map(|v| (u + v + winner_offset) % m).collect())
        .collect();
    let mut col_lookup = vec![0usize; m];
    let mut visited = vec![false; m];
    let mut cycle_cols = Vec::with_capacity(m);

    for _pass in 0..6 {
        let mut improved = false;
        for r1 in 0..m {
            for r2 in (r1 + 1)..m {
                for v in 0..m {
                    col_lookup[f_quasi[r1][v]] = v;
                }
                visited.fill(false);
                for v_start in 0..m {
                    if visited[v_start] {
                        continue;
                    }
                    cycle_cols.clear();
                    let mut cur_col = v_start;
                    for _ in 0..=m {
                        if visited[cur_col] {
                            break;
                        }
                        visited[cur_col] = true;
                        cycle_cols.push(cur_col);
                        let sym_in_r2 = f_quasi[r2][cur_col];
                        cur_col = col_lookup[sym_in_r2];
                    }
                    // Check if swapping `r1` and `r2` along this Kempe cycle strictly increases hits
                    let mut cur_hits = 0u64;
                    let mut swapped_hits = 0u64;
                    for &col in &cycle_cols {
                        let c1 = f_quasi[r1][col];
                        let c2 = f_quasi[r2][col];
                        cur_hits += cnt[r1][col][c1] + cnt[r2][col][c2];
                        swapped_hits += cnt[r1][col][c2] + cnt[r2][col][c1];
                    }
                    if swapped_hits > cur_hits {
                        for &col in &cycle_cols {
                            let tmp = f_quasi[r1][col];
                            f_quasi[r1][col] = f_quasi[r2][col];
                            f_quasi[r2][col] = tmp;
                            col_lookup[f_quasi[r1][col]] = col;
                        }
                        improved = true;
                    }
                }
            }
        }
        if !improved {
            break;
        }
    }
    verify_latin_square(&f_quasi, m);
    let (m_delta_quasi, g_quasi, w_quasi) = stats_for_combiner_rule(target_tensor, &f_quasi, m);

    QuasigroupMleStats {
        exact_whole_group: exact,
        total_pairs_evaluated: total_pairs,
        m_delta_mle,
        g_mle,
        w_mle,
        m_delta_quasi,
        g_quasi,
        w_quasi,
    }
}

// ---------------- 2,000,000-Pair 20-Block Delete-1 Jackknife Estimator ----------------

#[derive(Clone, Debug)]
pub struct JackknifeStats {
    pub n_pairs: usize,
    pub n_blocks: usize,
    pub winner_offset: usize,
    pub w_exact: f64,
    pub w_plugin: f64,
    pub w_jackknife: f64,
    pub se_jackknife: f64,
    pub plugin_abs_bias: f64,
    pub jackknife_abs_error: f64,
}

fn w_from_counts_at_offset(table: &[Vec<u64>], m: usize, offset: usize) -> f64 {
    let mut den = vec![0u64; m];
    let mut tot = 0u64;
    for s in 0..m {
        let d: u64 = table[s].iter().sum();
        den[s] = d;
        tot += d;
    }
    if tot == 0 {
        return 0.0;
    }
    let tot_f = tot as f64;
    let mut delta = 0.0f64;
    let mut q = vec![0.0f64; m];
    let mut pi = vec![0.0f64; m];
    for s in 0..m {
        if den[s] > 0 {
            let c = (s + offset) % m;
            q[s] = (den[s] as f64) / tot_f;
            pi[s] = (table[s][c] as f64) / (den[s] as f64);
            delta += q[s] * pi[s];
        }
    }
    if delta <= 0.0 {
        return 0.0;
    }
    let mut w = 0.0f64;
    for s in 0..m {
        if den[s] > 0 {
            let rel = pi[s] / delta - 1.0;
            w += q[s] * rel * rel;
        }
    }
    w
}

pub fn evaluate_jackknife_vs_exact(
    h: &[usize],
    m: usize,
    winner_offset: usize,
    w_exact: f64,
    n_pairs: usize,
    n_blocks: usize,
    seed: u64,
) -> JackknifeStats {
    assert!(n_blocks >= 2 && n_pairs.is_multiple_of(n_blocks));
    let block_pairs = n_pairs / n_blocks;
    let n = h.len();
    let n64 = n as u64;
    let mut block_tables = vec![vec![vec![0u64; m]; m]; n_blocks];
    let mut total_table = vec![vec![0u64; m]; m];
    let mut rng = SplitMix64::new(seed);

    for b_tab in block_tables.iter_mut() {
        for _ in 0..block_pairs {
            let i = rng.next_bounded(n64) as usize;
            let j = rng.next_bounded(n64) as usize;
            let s = (h[i] + h[j]) % m;
            let r = if i + j >= n { i + j - n } else { i + j };
            let c = h[r];
            b_tab[s][c] += 1;
            total_table[s][c] += 1;
        }
    }

    let w_plugin = w_from_counts_at_offset(&total_table, m, winner_offset);
    let mut loo_vals = Vec::with_capacity(n_blocks);
    let mut minus_table = vec![vec![0u64; m]; m];

    for b_tab in &block_tables {
        for s in 0..m {
            for c in 0..m {
                minus_table[s][c] = total_table[s][c] - b_tab[s][c];
            }
        }
        loo_vals.push(w_from_counts_at_offset(&minus_table, m, winner_offset));
    }

    let k_f = n_blocks as f64;
    let mean_loo = loo_vals.iter().sum::<f64>() / k_f;
    let w_jackknife = (k_f * w_plugin - (k_f - 1.0) * mean_loo).max(0.0);
    let sq_dev: f64 = loo_vals.iter().map(|&v| (v - mean_loo) * (v - mean_loo)).sum();
    let se_jackknife = (((k_f - 1.0) / k_f) * sq_dev).sqrt();

    JackknifeStats {
        n_pairs,
        n_blocks,
        winner_offset,
        w_exact,
        w_plugin,
        w_jackknife,
        se_jackknife,
        plugin_abs_bias: (w_plugin - w_exact).abs(),
        jackknife_abs_error: (w_jackknife - w_exact).abs(),
    }
}

// ---------------- Filter Label Builders ----------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FilterArm {
    IntervalX,
    ResidueX,
    QuadCharSignedY,
    ShaFeistelNull,
    MarginalShuffleNull,
    PlantedDlogIntervalPosCtrl,
    // Auxiliary diagnostics
    ShaXEvenDiag,
    OrbitShuffleDiag,
    PlantedSelectiveB0PosCtrl,
    Stage0Sha256StrX,
}

impl FilterArm {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::IntervalX => "interval_x",
            Self::ResidueX => "residue_x",
            Self::QuadCharSignedY => "quad_char_signed_y",
            Self::ShaFeistelNull => "sha_feistel_null",
            Self::MarginalShuffleNull => "marginal_shuffle_null",
            Self::PlantedDlogIntervalPosCtrl => "planted_dlog_interval_posctrl",
            Self::ShaXEvenDiag => "sha_x_even_diag",
            Self::OrbitShuffleDiag => "orbit_shuffle_diag",
            Self::PlantedSelectiveB0PosCtrl => "planted_selective_b0_posctrl",
            Self::Stage0Sha256StrX => "sha256_str_x",
        }
    }
}

/// Precomputed per-curve 256-bit FIPS SHA-256 digests (`[u8; 32]`) for `(x, y, inf)` and `x`
/// computed ONCE per curve in parallel across 64 threads, so `M`-grid sweeps don't recompute SHA-256 15x.
pub struct CurveShaCache {
    pub dig_xy: Vec<[u8; 32]>,
    pub dig_x: Vec<[u8; 32]>,
}

impl CurveShaCache {
    pub fn build_single_threaded(pts: &[AffinePoint]) -> Self {
        use crate::fp_curve::sha256;
        let n = pts.len();
        let mut dig_xy = vec![[0u8; 32]; n];
        let mut dig_x = vec![[0u8; 32]; n];
        let mut buf = [0u8; 17];
        for ((pt, out_xy), out_x) in pts.iter().zip(dig_xy.iter_mut()).zip(dig_x.iter_mut()) {
            buf[0] = u8::from(pt.inf);
            buf[1..9].copy_from_slice(&pt.x.to_le_bytes());
            buf[9..17].copy_from_slice(&pt.y.to_le_bytes());
            *out_xy = sha256(&buf);
            let x = if pt.inf { 0 } else { pt.x };
            *out_x = sha256(&x.to_le_bytes());
        }
        Self { dig_xy, dig_x }
    }

    pub fn build(pts: &[AffinePoint]) -> Self {
        use crate::fp_curve::sha256;
        let n = pts.len();
        let mut dig_xy = vec![[0u8; 32]; n];
        let mut dig_x = vec![[0u8; 32]; n];
        let workers = 64usize.min(n.max(1));
        let chunk_sz = n.div_ceil(workers);
        thread::scope(|s| {
            for ((p_ch, xy_ch), x_ch) in pts
                .chunks(chunk_sz)
                .zip(dig_xy.chunks_mut(chunk_sz))
                .zip(dig_x.chunks_mut(chunk_sz))
            {
                s.spawn(move || {
                    let mut buf = [0u8; 17];
                    for ((pt, out_xy), out_x) in p_ch.iter().zip(xy_ch.iter_mut()).zip(x_ch.iter_mut()) {
                        buf[0] = u8::from(pt.inf);
                        buf[1..9].copy_from_slice(&pt.x.to_le_bytes());
                        buf[9..17].copy_from_slice(&pt.y.to_le_bytes());
                        *out_xy = sha256(&buf);
                        let x = if pt.inf { 0 } else { pt.x };
                        *out_x = sha256(&x.to_le_bytes());
                    }
                });
            }
        });
        Self { dig_xy, dig_x }
    }
}

#[inline]
fn mod_be_256(dig: &[u8; 32], m: usize) -> usize {
    let mut rem: u64 = 0;
    let m64 = m as u64;
    for &b in dig {
        rem = ((rem << 8) | (b as u64)) % m64;
    }
    rem as usize
}

/// Fast `build_filter_labels` variant accepting an optional `&CurveShaCache`.
pub fn build_filter_labels_cached(
    arm: FilterArm,
    pts: &[AffinePoint],
    p: u64,
    m: usize,
    seed: u64,
    sha_cache: Option<&CurveShaCache>,
) -> (Vec<usize>, usize) {
    if let Some(cache) = sha_cache {
        match arm {
            FilterArm::ShaFeistelNull => {
                let raw: Vec<usize> = cache.dig_xy.iter().map(|d| mod_be_256(d, m)).collect();
                return compact_nonempty(raw, m);
            }
            FilterArm::ShaXEvenDiag => {
                let raw: Vec<usize> = cache.dig_x.iter().map(|d| mod_be_256(d, m)).collect();
                return compact_nonempty(raw, m);
            }
            FilterArm::PlantedSelectiveB0PosCtrl => {
                let n = pts.len();
                let n128 = n as u128;
                let m128 = m as u128;
                let half_m = (m / 2).max(1);
                let rem_m = (m - half_m).max(1);
                let mut raw = vec![0usize; n];
                for (i, slot) in raw.iter_mut().enumerate() {
                    let d_bucket = (((i as u128) * m128) / n128) as usize;
                    if d_bucket < half_m {
                        *slot = d_bucket;
                    } else {
                        *slot = half_m + mod_be_256(&cache.dig_xy[i], rem_m);
                    }
                }
                return compact_nonempty(raw, m);
            }
            _ => {}
        }
    }
    build_filter_labels(arm, pts, p, m, seed)
}

fn compact_nonempty(mut raw: Vec<usize>, m: usize) -> (Vec<usize>, usize) {
    let mut counts = vec![0usize; m];
    for &c in &raw {
        counts[c] += 1;
    }
    if counts.iter().all(|&c| c > 0) {
        return (raw, m);
    }
    let mut remap = vec![0usize; m];
    let mut m_eff = 0usize;
    for (c, &cnt) in counts.iter().enumerate() {
        if cnt > 0 {
            remap[c] = m_eff;
            m_eff += 1;
        }
    }
    for slot in &mut raw {
        *slot = remap[*slot];
    }
    (raw, m_eff)
}

/// Build label vector `h[0..N]` in discrete-log indexing (`pts[i] = [i]G_0`), and perform
/// `M_eff` non-empty bucket compaction if needed so empty buckets never survive.
pub fn build_filter_labels(
    arm: FilterArm,
    pts: &[AffinePoint],
    p: u64,
    m: usize,
    seed: u64,
) -> (Vec<usize>, usize) {
    let n = pts.len();
    let mut raw = vec![0usize; n];
    match arm {
        FilterArm::IntervalX => {
            for (i, pt) in pts.iter().enumerate() {
                let x = if pt.inf { 0 } else { pt.x };
                raw[i] = (((x as u128) * (m as u128)) / (p as u128)) as usize;
            }
        }
        FilterArm::ResidueX => {
            for (i, pt) in pts.iter().enumerate() {
                let x = if pt.inf { 0 } else { pt.x };
                raw[i] = (x as usize) % m;
            }
        }
        FilterArm::QuadCharSignedY => {
            assert!(m == 16 || m == 32);
            let k_bits = if m == 16 { 3 } else { 4 };
            for (i, pt) in pts.iter().enumerate() {
                let (x, y_par) = if pt.inf { (0i64, 0usize) } else { (pt.x as i64, (pt.y & 1) as usize) };
                let mut mask = y_par;
                for j in 0..k_bits {
                    let leg = legendre_symbol(x - (j as i64), p);
                    if leg >= 0 {
                        mask |= 1usize << (j + 1);
                    }
                }
                raw[i] = mask;
            }
        }
        FilterArm::ShaFeistelNull => {
            for (i, pt) in pts.iter().enumerate() {
                raw[i] = sha256_xy_mod(pt.x, pt.y, pt.inf, m);
            }
        }
        FilterArm::ShaXEvenDiag => {
            for (i, pt) in pts.iter().enumerate() {
                let x = if pt.inf { 0 } else { pt.x };
                raw[i] = sha256_x_even_mod(x, m);
            }
        }
        FilterArm::Stage0Sha256StrX => {
            for (i, pt) in pts.iter().enumerate() {
                let x = if pt.inf { 0 } else { pt.x };
                raw[i] = sha256_decimal_str_mod(x, m);
            }
        }
        FilterArm::MarginalShuffleNull => {
            for (i, pt) in pts.iter().enumerate() {
                let x = if pt.inf { 0 } else { pt.x };
                raw[i] = (((x as u128) * (m as u128)) / (p as u128)) as usize;
            }
            let mut rng = SplitMix64::new(seed);
            for i in (1..n).rev() {
                let j = rng.next_bounded((i + 1) as u64) as usize;
                raw.swap(i, j);
            }
        }
        FilterArm::OrbitShuffleDiag => {
            assert_eq!(n % 2, 1);
            for (i, pt) in pts.iter().enumerate() {
                let x = if pt.inf { 0 } else { pt.x };
                raw[i] = (((x as u128) * (m as u128)) / (p as u128)) as usize;
            }
            let half = (n - 1) / 2;
            let mut orbit_labels: Vec<usize> = (1..=half).map(|i| raw[i]).collect();
            let mut rng = SplitMix64::new(seed);
            for i in (1..half).rev() {
                let j = rng.next_bounded((i + 1) as u64) as usize;
                orbit_labels.swap(i, j);
            }
            for (idx, &lbl) in orbit_labels.iter().enumerate() {
                let i = idx + 1;
                raw[i] = lbl;
                raw[n - i] = lbl;
            }
        }
        FilterArm::PlantedDlogIntervalPosCtrl => {
            let n128 = n as u128;
            let m128 = m as u128;
            for (i, slot) in raw.iter_mut().enumerate() {
                *slot = (((i as u128) * m128) / n128) as usize;
            }
        }
        FilterArm::PlantedSelectiveB0PosCtrl => {
            // Half-alphabet inhomogeneous discrete-log leak: points in dlog intervals `0 .. m/2 - 1`
            // retain their sum-compatible dlog bucket, while points in `m/2 .. m - 1` are hashed
            // onto `m/2 .. m - 1` via FIPS SHA-256(x, y), creating strong non-decaying O(1) bucket variance W!
            let n128 = n as u128;
            let m128 = m as u128;
            let half_m = (m / 2).max(1);
            let rem_m = (m - half_m).max(1);
            for (i, pt) in pts.iter().enumerate() {
                let d_bucket = (((i as u128) * m128) / n128) as usize;
                if d_bucket < half_m {
                    raw[i] = d_bucket;
                } else {
                    raw[i] = half_m + sha256_xy_mod(pt.x, pt.y, pt.inf, rem_m);
                }
            }
        }
    }

    // Compact non-empty buckets -> M_eff
    let mut counts = vec![0usize; m];
    for &c in &raw {
        counts[c] += 1;
    }
    if counts.iter().all(|&c| c > 0) {
        return (raw, m);
    }
    let mut remap = vec![0usize; m];
    let mut m_eff = 0usize;
    for (c, &cnt) in counts.iter().enumerate() {
        if cnt > 0 {
            remap[c] = m_eff;
            m_eff += 1;
        }
    }
    for slot in &mut raw {
        *slot = remap[*slot];
    }
    (raw, m_eff)
}

// ---------------- Linear Regression Helpers ----------------

#[derive(Clone, Copy, Debug)]
pub struct Ols1dResult {
    pub slope: f64,
    pub intercept: f64,
    pub se_slope: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
    pub r2: f64,
}

pub fn ols_1d(xs: &[f64], ys: &[f64]) -> Ols1dResult {
    let n = xs.len();
    assert!(n >= 3 && n == ys.len());
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0f64;
    let mut sxy = 0.0f64;
    let mut syy = 0.0f64;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut rss = 0.0f64;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let res = y - (intercept + slope * x);
        rss += res * res;
    }
    let dof = (n - 2) as f64;
    let se_slope = ((rss / dof) / sxx).sqrt();
    let r2 = if syy > 0.0 { (1.0 - rss / syy).clamp(0.0, 1.0) } else { 1.0 };
    Ols1dResult {
        slope,
        intercept,
        se_slope,
        ci95_lo: slope - 1.96 * se_slope,
        ci95_hi: slope + 1.96 * se_slope,
        r2,
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Ols2dResult {
    pub intercept: f64,
    pub alpha_m: f64,
    pub se_alpha_m: f64,
    pub beta_p: f64,
    pub se_beta_p: f64,
    pub r2: f64,
}

/// 2D OLS `y = beta_0 + alpha_m * ln_m + beta_p * ln_p` via exact 3x3 Gauss-Jordan inversion.
pub fn ols_2d(ln_ms: &[f64], ln_ps: &[f64], ys: &[f64]) -> Ols2dResult {
    let n = ys.len();
    assert!(n >= 5 && ln_ms.len() == n && ln_ps.len() == n);
    let mut xtx = [[0.0f64; 3]; 3];
    let mut xty = [0.0f64; 3];
    for i in 0..n {
        let row = [1.0, ln_ms[i], ln_ps[i]];
        for r in 0..3 {
            xty[r] += row[r] * ys[i];
            for c in 0..3 {
                xtx[r][c] += row[r] * row[c];
            }
        }
    }
    // Invert 3x3 `xtx`
    let mut aug = [[0.0f64; 6]; 3];
    for r in 0..3 {
        for c in 0..3 {
            aug[r][c] = xtx[r][c];
        }
        aug[r][3 + r] = 1.0;
    }
    for col in 0..3 {
        let mut piv = col;
        for r in (col + 1)..3 {
            if aug[r][col].abs() > aug[piv][col].abs() {
                piv = r;
            }
        }
        aug.swap(col, piv);
        let diag = aug[col][col];
        assert!(diag.abs() > 1e-12, "singular 2D OLS design matrix");
        for val in aug[col].iter_mut() {
            *val /= diag;
        }
        for r in 0..3 {
            if r != col {
                let factor = aug[r][col];
                let piv_row = aug[col];
                for c in 0..6 {
                    aug[r][c] -= factor * piv_row[c];
                }
            }
        }
    }
    let mut inv = [[0.0f64; 3]; 3];
    let mut beta = [0.0f64; 3];
    for r in 0..3 {
        for c in 0..3 {
            inv[r][c] = aug[r][3 + c];
            beta[r] += inv[r][c] * xty[c];
        }
    }
    let my = ys.iter().sum::<f64>() / (n as f64);
    let mut rss = 0.0f64;
    let mut syy = 0.0f64;
    for i in 0..n {
        let pred = beta[0] + beta[1] * ln_ms[i] + beta[2] * ln_ps[i];
        let res = ys[i] - pred;
        rss += res * res;
        let dy = ys[i] - my;
        syy += dy * dy;
    }
    let s2 = rss / ((n - 3) as f64);
    let se_alpha_m = (s2 * inv[1][1]).max(0.0).sqrt();
    let se_beta_p = (s2 * inv[2][2]).max(0.0).sqrt();
    let r2 = if syy > 0.0 { (1.0 - rss / syy).clamp(0.0, 1.0) } else { 1.0 };
    Ols2dResult {
        intercept: beta[0],
        alpha_m: beta[1],
        se_alpha_m,
        beta_p: beta[2],
        se_beta_p,
        r2,
    }
}
