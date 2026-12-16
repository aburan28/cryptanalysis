//! Section 5.1 column family for the ECC2K-130 branch-prefix construction.
//!
//! Given formal digit length `d` and odd radix `B`, builds the `s0 = 3d-1`
//! columns
//!
//! ```text
//!   (B^j, 0)      0 <= j < 2d-1,
//!   (-B^j u)      0 <= j < d,
//! ```
//!
//! with `u = (0,-1)` (so the second block is `(0, B^j)`), then greedily
//! shifts every non-first column by a small multiple `h*e_1` (`0 <= h <=
//! 6d+2`) so its representative point is affine and its abscissa differs
//! from all previous representative points and their negatives.

use crate::binary_ecc::f2m::F2mElement;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Column {
    pub original: (i128, i128),
    pub shift: i64,
    pub shifted: (i128, i128),
    pub x: F2mElement,
}

#[derive(Clone, Debug)]
pub struct ShiftedColumns {
    pub d: u64,
    pub b: u64,
    pub s0: usize,
    pub columns: Vec<Column>,
}

fn pow_i128(base: u64, exp: u32) -> i128 {
    let mut v: i128 = 1;
    for _ in 0..exp {
        v = v.checked_mul(base as i128).expect("B-power overflows i128");
    }
    v
}

/// Build the shifted Section 5.1 column family.
///
/// `image_x(a,b)` returns `None` for `O`, or `Some(x(P_a + b Q))` for the
/// affine image, using the curve points for the current instance.
pub fn build_shifted_columns<F>(
    d: u64,
    b: u64,
    mut image_x: F,
) -> Result<ShiftedColumns, String>
where
    F: FnMut(i128, i128) -> Option<F2mElement>,
{
    if d == 0 || b <= 1 || b % 2 == 0 {
        return Err("d must be positive and B odd > 1".into());
    }
    let s0 = (3 * d - 1) as usize;
    let max_shift = 6 * d + 2;
    let mut columns: Vec<Column> = Vec::with_capacity(s0);
    let mut seen_x: Vec<F2mElement> = Vec::with_capacity(s0);

    for j in 0..s0 {
        let original = if (j as u64) < 2 * d - 1 {
            (pow_i128(b, j as u32), 0i128)
        } else {
            let k = (j as u64) - (2 * d - 1);
            (0i128, pow_i128(b, k as u32))
        };
        let h_start = if j == 0 { 0 } else { 0 };
        let h_end = if j == 0 { 0 } else { max_shift as i64 };
        let mut chosen = None;
        for h in h_start..=h_end {
            let shifted = (original.0 + h as i128, original.1);
            if let Some(x) = image_x(shifted.0, shifted.1) {
                // The negative point has the same x-coordinate on binary
                // curves (negation flips y only), so distinct x handles both.
                if !seen_x.iter().any(|prev| prev == &x) {
                    chosen = Some((h, shifted, x));
                    break;
                }
            }
        }
        let (shift, shifted, x) = chosen
            .ok_or_else(|| format!("no admissible shift for column {j}"))?;
        seen_x.push(x.clone());
        columns.push(Column {
            original,
            shift,
            shifted,
            x,
        });
    }
    Ok(ShiftedColumns {
        d,
        b,
        s0,
        columns,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::binary_ecc::f2m::IrreduciblePoly;
    use crate::cryptanalysis::ecc2k130_l12::F2Ctx;
    
    #[test]
    fn builds_distinct_shifted_columns_for_small_schedule() {
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let d = 3u64;
        let b = 5u64;
        // Synthetic injective affine-image map to test column/shift logic:
        // x is a non-cubic encoding of (a,b) via two field elements, except
        // collisions are impossible because hash is monotone below 2^5.
        let mut ctr = 1u64;
        let image = |a: i128, b: i128| -> Option<F2mElement> {
            // Return None for O at (0,0).
            if a == 0 && b == 0 { return None; }
            let x = F2mElement::from_biguint(&num_bigint::BigUint::from(ctr), 8);
            ctr = ctr.wrapping_add(1).min(255);
            Some(x)
        };
        let res = build_shifted_columns(d, b, image).unwrap();
        assert_eq!(res.s0, 8);
        assert_eq!(res.columns.len(), 8);
        assert_eq!(res.columns[0].shift, 0);
        // First 2d-1 columns are e1 powers; last d are e2 powers.
        assert_eq!(res.columns[0].original, (1, 0));
        assert_eq!(res.columns[1].original, (5, 0));
        assert_eq!(res.columns[5].original, (0, 1));
        // Check all image abscissae distinct.
        for i in 0..res.columns.len() {
            for j in 0..i {
                assert_ne!(res.columns[i].x, res.columns[j].x);
            }
        }
        let _ = ctx;
    }
}
