//! Section 5 digit-box prefix decomposition and live Section 4.6 oracle.
//!
//! `partition_digit_boxes` splits `{0, ..., N-1}` into disjoint base-B boxes;
//! this module enumerates each box's lattice indices and provides a
//! `PrefixOracle` whose per-box evaluator can be a Section 5/6/7 branch
//! evaluator.

use num_bigint::{BigInt, BigUint};
use num_traits::Zero;

use crate::binary_ecc::f2m::F2mElement;
use crate::cryptanalysis::ecc2k130_l12::F2Ctx;
use crate::cryptanalysis::ecc2k130_l12_digitboxes::{partition_digit_boxes, DigitBox};
use crate::cryptanalysis::ecc2k130_l12_prefix::{PrefixOracle, PrefixShift};

/// Enumerate all integer indices represented by one digit box.
pub fn digit_box_indices(
    bx: &DigitBox,
    radix: u64,
    digits: usize,
) -> Result<Vec<BigUint>, String> {
    if radix <= 1 || radix % 2 == 0 || digits == 0 {
        return Err("invalid digit-box radix/digit count".into());
    }
    if bx.axes.len() != bx.ell + 1 || bx.axes.len() > digits {
        return Err("digit-box axis count exceeds digit length".into());
    }
    let mut powers = Vec::with_capacity(digits);
    powers.push(BigUint::from(1u8));
    for _ in 1..digits {
        powers.push(powers.last().unwrap() * BigUint::from(radix));
    }
    let mut fixed = vec![BigUint::zero(); digits];
    for (k, v) in &bx.fixed_high {
        if *k >= digits {
            return Err("fixed digit index out of range".into());
        }
        let s = v.to_string();
        fixed[*k] = s.parse::<BigUint>().map_err(|_| "invalid fixed digit".to_string())?;
    }
    let mut out = Vec::new();
    let mut z = vec![0u64; bx.axes.len()];
    fn rec(
        axis: usize,
        bx: &DigitBox,
        powers: &[BigUint],
        fixed: &[BigUint],
        z: &mut [u64],
        out: &mut Vec<BigUint>,
    ) {
        if axis == bx.axes.len() {
            let mut value = BigUint::zero();
            for (k, &zk) in z.iter().enumerate() {
                value += BigUint::from(zk) * &powers[k];
            }
            for k in bx.axes.len()..powers.len() {
                value += &fixed[k] * &powers[k];
            }
            out.push(value);
            return;
        }
        for v in 0..bx.axes[axis] {
            z[axis] = v;
            rec(axis + 1, bx, powers, fixed, z, out);
        }
    }
    rec(0, bx, &powers, &fixed, &mut z, &mut out);
    Ok(out)
}

/// Sum a per-box `F_{2^m}` evaluator over the Section 5 digit-box partition
/// of `{0, ..., N-1}`.
pub fn digit_box_prefix_sum<F>(
    ctx: F2Ctx<'_>,
    n: &BigUint,
    radix: u64,
    digits: usize,
    mut box_eval: F,
) -> Result<F2mElement, String>
where
    F: for<'b> FnMut(&'b DigitBox) -> Result<F2mElement, String>,
{
    let boxes = partition_digit_boxes(n, radix, digits)?;
    let mut acc = ctx.zero();
    for bx in &boxes {
        let v = box_eval(bx)?;
        acc = ctx.add(&acc, &v);
    }
    Ok(acc)
}

/// A live Section 4.6 prefix oracle whose prefix value is obtained by
/// partitioning `{0, ..., N-1}` into digit boxes and applying a caller
/// supplied Section 5/6/7 box evaluator.
pub struct DigitBoxPrefixOracle<'a, F> {
    pub ctx: F2Ctx<'a>,
    pub radix: u64,
    pub digits: usize,
    pub box_eval: F,
}

impl<'a, F> PrefixOracle for DigitBoxPrefixOracle<'a, F>
where
    F: for<'b> FnMut(PrefixShift, &'b DigitBox) -> Result<F2mElement, String>,
{
    type Weight = F2mElement;

    fn prefix(&mut self, shift: PrefixShift, n: &BigUint) -> F2mElement {
        let ctx = self.ctx;
        let radix = self.radix;
        let digits = self.digits;
        let box_eval = &mut self.box_eval;
        digit_box_prefix_sum(ctx, n, radix, digits, |bx| box_eval(shift, bx))
            .expect("digit-box prefix evaluator failed")
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::binary_ecc::f2m::{F2mElement, IrreduciblePoly};

    #[test]
    fn digit_box_indices_and_prefix_sum_match_direct_iteration() {
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let radix = 3u64;
        let digits = 3usize;
        for n in [0u64, 1, 5, 13, 26] {
            let nb = BigUint::from(n);
            let direct = {
                let mut acc = ctx.zero();
                for i in 0..n {
                    if i % 2 == 0 {
                        acc = ctx.add(&acc, &ctx.one());
                    }
                }
                acc
            };
            let got = digit_box_prefix_sum(ctx, &nb, radix, digits, |bx| {
                let mut acc = ctx.zero();
                for i in digit_box_indices(bx, radix, digits)? {
                    if (i % BigUint::from(2u8)).is_zero() {
                        acc = ctx.add(&acc, &ctx.one());
                    }
                }
                Ok(acc)
            }).unwrap();
            assert_eq!(got, direct, "N={n}");
        }
        let _ = F2mElement::zero(8);
    }
}
