//! Exact radix-2 NTT cyclic convolution over Z/rZ using a 62-bit NTT-friendly prime Q.

use crate::arith::{mod_add, mod_inv, mod_mul, mod_pow, mod_sub, OpCounter};

/// 62-bit NTT-friendly prime Q = 29 * 2^57 + 1 = 4179340454199820289 > 2 * r * B^4.
pub const NTT_PRIME: u64 = 4_179_340_454_199_820_289;
pub const NTT_ROOT: u64 = 3;

/// In-place iterative radix-2 Cooley-Tukey NTT over F_Q with exact F_Q op counting.
pub fn ntt_inplace(a: &mut [u64], invert: bool, ops: &mut OpCounter) {
    let n = a.len();
    assert!(n.is_power_of_two());
    if n <= 1 {
        return;
    }

    // Bit-reversal permutation
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if i < j {
            a.swap(i, j);
        }
    }

    let mut len = 2usize;
    while len <= n {
        let mut wlen = mod_pow(NTT_ROOT, (NTT_PRIME - 1) / (len as u64), NTT_PRIME);
        if invert {
            wlen = mod_inv(wlen, NTT_PRIME).expect("wlen invertible");
        }
        let half = len >> 1;
        let mut i = 0usize;
        while i < n {
            let mut w = 1u64;
            for k in 0..half {
                let u = a[i + k];
                let v = mod_mul(a[i + k + half], w, NTT_PRIME);
                a[i + k] = mod_add(u, v, NTT_PRIME);
                a[i + k + half] = mod_sub(u, v, NTT_PRIME);
                w = mod_mul(w, wlen, NTT_PRIME);
                // 1 butterfly mul + 1 twiddle update mul + 2 butterfly add/sub
                ops.ntt_muls += 2;
                ops.ntt_adds += 2;
            }
            i += len;
        }
        len <<= 1;
    }

    if invert {
        let inv_n = mod_inv(n as u64, NTT_PRIME).expect("n invertible");
        for x in a.iter_mut() {
            *x = mod_mul(*x, inv_n, NTT_PRIME);
            ops.ntt_muls += 1;
        }
    }
}

/// Exact cyclic convolution over Z/rZ via radix-2 NTT:
/// out[s] = sum_{u=0}^{r-1} a[u] * b[(s - u) mod r].
pub fn cyclic_conv_ntt(a: &[u64], b: &[u64], r: usize, ops: &mut OpCounter) -> Vec<u64> {
    assert_eq!(a.len(), r);
    assert_eq!(b.len(), r);
    let n_ntt = (2 * r).next_power_of_two();
    let mut fa = vec![0u64; n_ntt];
    let mut fb = vec![0u64; n_ntt];
    fa[..r].copy_from_slice(a);
    fb[..r].copy_from_slice(b);

    ntt_inplace(&mut fa, false, ops);
    ntt_inplace(&mut fb, false, ops);
    for i in 0..n_ntt {
        fa[i] = mod_mul(fa[i], fb[i], NTT_PRIME);
        ops.ntt_muls += 1;
    }
    ntt_inplace(&mut fa, true, ops);

    let mut out = vec![0u64; r];
    for (s, slot) in out.iter_mut().enumerate() {
        let hi = if s + r < 2 * r - 1 { fa[s + r] } else { 0 };
        *slot = fa[s] + hi;
        if s + r < 2 * r - 1 {
            ops.ntt_adds += 1;
        }
    }
    out
}

/// Exact cyclic auto-convolution conv(a, a) over Z/rZ (only 1 forward + 1 inverse NTT).
pub fn cyclic_conv_sq_ntt(a: &[u64], r: usize, ops: &mut OpCounter) -> Vec<u64> {
    assert_eq!(a.len(), r);
    let n_ntt = (2 * r).next_power_of_two();
    let mut fa = vec![0u64; n_ntt];
    fa[..r].copy_from_slice(a);

    ntt_inplace(&mut fa, false, ops);
    for x in fa.iter_mut() {
        *x = mod_mul(*x, *x, NTT_PRIME);
        ops.ntt_muls += 1;
    }
    ntt_inplace(&mut fa, true, ops);

    let mut out = vec![0u64; r];
    for (s, slot) in out.iter_mut().enumerate() {
        let hi = if s + r < 2 * r - 1 { fa[s + r] } else { 0 };
        *slot = fa[s] + hi;
        if s + r < 2 * r - 1 {
            ops.ntt_adds += 1;
        }
    }
    out
}
