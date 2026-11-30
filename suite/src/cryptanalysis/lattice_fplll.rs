//! LLL reduction through the system libfplll (feature `fplll`).
//!
//! fplll (LGPL-2.1-or-later) is reached through the 60-line C++ shim
//! `csrc/fplll_shim.cpp` and linked dynamically by `build.rs`; it is never
//! vendored or linked statically, so this MIT crate stays MIT.  The reduction
//! is untrusted: every result is re-checked with the exact integer test
//! [`is_lll_reduced`] (no floats), which is the mandatory postcondition, and
//! the Gram determinant (the lattice) is checked unchanged.
//!
//! fplll's default `eta = 0.51` leaves `|mu| ≤ 0.51`, which the exact check
//! (`|mu| ≤ 1/2`) rejects; `eta = 0.5` is accepted by fplll 5.4.5 and passes.

use std::ffi::CString;
use std::os::raw::{c_char, c_double, c_int};

use num_bigint::BigInt;
use num_traits::Num;

use crate::cryptanalysis::lattice::{gram_determinant, is_lll_reduced};

/// Size-reduction parameter handed to fplll (see the module note).
const ETA: f64 = 0.5;

// Shim error codes (negative; positive values are fplll's own status).
const ERR_EXCEPTION: c_int = -1;
const ERR_ALLOC: c_int = -2;
const ERR_PARSE: c_int = -3;
const ERR_ARGS: c_int = -4;

extern "C" {
    #[link_name = "fplll_lll_reduce"]
    fn shim_lll_reduce(
        rows: c_int,
        cols: c_int,
        entries: *const *const c_char,
        delta: c_double,
        eta: c_double,
        out: *mut *mut *mut c_char,
    ) -> c_int;
    fn fplll_shim_free(n: c_int, p: *mut *mut c_char);
}

fn shim_error(code: c_int) -> &'static str {
    match code {
        ERR_EXCEPTION => "fplll shim: C++ exception",
        ERR_ALLOC => "fplll shim: allocation failure",
        ERR_PARSE => "fplll shim: entry is not a decimal integer",
        ERR_ARGS => "fplll shim: bad arguments",
        c if c > 0 => "fplll reported a reduction failure",
        _ => "fplll shim: unknown error",
    }
}

/// Run the shim on row-major decimal `entries`, returning the reduced
/// entries as decimal strings in the same layout.
fn call_shim(
    rows: usize,
    cols: usize,
    entries: &[CString],
    delta: f64,
    eta: f64,
) -> Result<Vec<String>, &'static str> {
    if rows == 0 || cols == 0 || entries.len() != rows * cols {
        return Err("fplll shim: bad dimensions");
    }
    let (r, c) = match (c_int::try_from(rows), c_int::try_from(cols)) {
        (Ok(r), Ok(c))
            if rows
                .checked_mul(cols)
                .is_some_and(|n| c_int::try_from(n).is_ok()) =>
        {
            (r, c)
        }
        _ => return Err("fplll shim: basis too large"),
    };
    let ptrs: Vec<*const c_char> = entries.iter().map(|s| s.as_ptr()).collect();
    let mut out: *mut *mut c_char = std::ptr::null_mut();
    // SAFETY: `ptrs` holds `rows * cols` pointers to NUL-terminated strings
    // that outlive the call (`entries` is borrowed); `out` is a valid place
    // for the result pointer.  The shim does not retain `ptrs`.
    let code = unsafe { shim_lll_reduce(r, c, ptrs.as_ptr(), delta, eta, &mut out) };
    if code != 0 {
        return Err(shim_error(code));
    }
    if out.is_null() {
        return Err("fplll shim: null result");
    }
    let n = rows * cols;
    let mut res = Vec::with_capacity(n);
    let mut ok = true;
    for i in 0..n {
        // SAFETY: on success `out` points to `n` malloc'd NUL-terminated
        // decimal strings owned by the shim until `fplll_shim_free`.
        let p = unsafe { *out.add(i) };
        if p.is_null() {
            ok = false;
            break;
        }
        // SAFETY: `p` is non-null and NUL-terminated (see above).
        match unsafe { std::ffi::CStr::from_ptr(p) }.to_str() {
            Ok(s) => res.push(s.to_owned()),
            Err(_) => {
                ok = false;
                break;
            }
        }
    }
    // SAFETY: releases exactly the array and strings the shim allocated;
    // `out` is not used afterwards.
    unsafe { fplll_shim_free(c_int::try_from(n).unwrap_or(0), out) };
    if ok {
        Ok(res)
    } else {
        Err("fplll shim: malformed output")
    }
}

/// LLL-reduce `basis` in place with fplll (`eta = 0.5`), then verify with the
/// exact integer check [`is_lll_reduced`] and the Gram determinant.
///
/// Contract as `lll_compress`: `delta` in `(1/4, 1)`, rectangular non-empty
/// rows, linearly independent.  On any `Err` the basis is left unchanged.
pub fn fplll_lll_reduce(basis: &mut [Vec<BigInt>], delta: f64) -> Result<(), &'static str> {
    if !(0.25 < delta && delta < 1.0) {
        return Err("delta must be in (1/4, 1)");
    }
    let n = basis.len();
    if n == 0 {
        return Ok(());
    }
    let dim = basis[0].len();
    if dim == 0 {
        return Err("basis vectors must be non-empty");
    }
    if basis.iter().any(|v| v.len() != dim) {
        return Err("basis vectors must have equal length");
    }
    if n > dim {
        return Err("basis must have at most as many rows as columns");
    }
    let det_before = gram_determinant(basis).ok_or("basis vectors are linearly dependent")?;
    let entries: Vec<CString> = basis
        .iter()
        .flatten()
        .map(|x| CString::new(x.to_string()).map_err(|_| "entry contains NUL"))
        .collect::<Result<_, _>>()?;
    let out = call_shim(n, dim, &entries, delta, ETA)?;
    let mut reduced = Vec::with_capacity(n);
    for row in out.chunks(dim) {
        let v: Result<Vec<BigInt>, _> = row.iter().map(|s| BigInt::from_str_radix(s, 10)).collect();
        reduced.push(v.map_err(|_| "fplll shim: unparsable output entry")?);
    }
    // Mandatory postcondition: exact integer LLL check, no floats.
    if !is_lll_reduced(&reduced, delta) {
        return Err("fplll output failed the exact LLL check");
    }
    // Same lattice: unimodular operations preserve the Gram determinant.
    if gram_determinant(&reduced).as_ref() != Some(&det_before) {
        return Err("fplll output changed the lattice determinant");
    }
    for (dst, src) in basis.iter_mut().zip(reduced) {
        *dst = src;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::lattice::lll_compress;

    fn b(rows: &[&[i64]]) -> Vec<Vec<BigInt>> {
        rows.iter()
            .map(|r| r.iter().map(|&x| BigInt::from(x)).collect())
            .collect()
    }

    fn knapsack(n: usize, seed: u64) -> Vec<Vec<BigInt>> {
        // Deterministic xorshift entries; rows (a_i, 0.., 1, ..0): full rank.
        let mut s = seed | 1;
        let mut rows = vec![vec![BigInt::from(0); n + 1]; n];
        for (i, row) in rows.iter_mut().enumerate() {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            row[0] = BigInt::from(s >> 8);
            row[i + 1] = BigInt::from(1);
        }
        rows
    }

    #[test]
    fn lattice_fplll_agrees_with_compress_on_small_bases() {
        let mut cases = vec![
            b(&[&[1, 1, 1], &[-1, 0, 2], &[3, 5, 6]]),
            knapsack(6, 7),
            knapsack(10, 99),
        ];
        cases.push(b(&[&[201, 37], &[1648, 297]]));
        for basis in cases {
            let det = gram_determinant(&basis).unwrap();
            let (mut f, mut c) = (basis.clone(), basis.clone());
            fplll_lll_reduce(&mut f, 0.99).unwrap();
            lll_compress(&mut c, 0.99).unwrap();
            assert!(is_lll_reduced(&f, 0.99));
            assert!(is_lll_reduced(&c, 0.99));
            assert_eq!(gram_determinant(&f).unwrap(), det);
            assert_eq!(gram_determinant(&c).unwrap(), det);
        }
    }

    #[test]
    fn lattice_fplll_rejects_bad_input_and_leaves_basis_unchanged() {
        let orig = b(&[&[1, 2], &[2, 4]]);
        let mut dep = orig.clone();
        assert!(fplll_lll_reduce(&mut dep, 0.99).is_err());
        assert_eq!(dep, orig);
        let mut ragged = vec![
            vec![BigInt::from(1)],
            vec![BigInt::from(1), BigInt::from(2)],
        ];
        assert!(fplll_lll_reduce(&mut ragged, 0.99).is_err());
        let mut ok = b(&[&[1, 0], &[0, 1]]);
        assert!(fplll_lll_reduce(&mut ok, 1.0).is_err());
        assert!(fplll_lll_reduce(&mut ok, 0.25).is_err());
        assert_eq!(fplll_lll_reduce(&mut [], 0.99), Ok(()));
    }

    #[test]
    fn lattice_fplll_malformed_entry_returns_err_not_ub() {
        // Test-only hook: feed the shim strings that are not integers.
        for bad in ["12x", "", "-", "0x10", "1.5"] {
            let entries = vec![
                CString::new("5").unwrap(),
                CString::new(bad).unwrap(),
                CString::new("0").unwrap(),
                CString::new("7").unwrap(),
            ];
            assert_eq!(
                call_shim(2, 2, &entries, 0.99, 0.5),
                Err("fplll shim: entry is not a decimal integer"),
                "{bad:?}"
            );
        }
        // Well-formed control through the same hook.
        let entries: Vec<CString> = ["5", "0", "0", "7"]
            .iter()
            .map(|s| CString::new(*s).unwrap())
            .collect();
        assert!(call_shim(2, 2, &entries, 0.99, 0.5).is_ok());
        // Wrong shape is refused before the FFI call.
        assert!(call_shim(3, 2, &entries, 0.99, 0.5).is_err());
    }
}
