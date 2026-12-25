//! Direct evaluation of specialized Section 5.3 affine edge-term weights over
//! a digit box, used as the small-scale reference for the analytic plan
//! evaluator.

use num_bigint::{BigInt, BigUint};
use num_rational::BigRational;
use num_traits::{One, Zero};

use crate::cryptanalysis::ecc2k130_l12::F2Ctx;
use crate::cryptanalysis::ecc2k130_l12_branch::BranchNet;
use crate::cryptanalysis::ecc2k130_l12_digitboxes::{specialize_for_box, DigitBox};
use crate::cryptanalysis::ecc2k130_l12_edges::AffineEdgeTerm;
use crate::cryptanalysis::ecc2k130_l12_quotient::regular_quotient;
use crate::cryptanalysis::ecc2k130_l12_series::F2Series;
use crate::cryptanalysis::ecc2k130_l12_vectors::AffineVectorMap;
use crate::binary_ecc::f2m::F2mElement;

fn eval_map_i64(map: &AffineVectorMap, z: &[BigInt]) -> Result<Vec<i64>, String> {
    let out = map.eval(z)?;
    out.into_iter()
        .map(|x| x.to_string().parse::<i64>().map_err(|_| "index exceeds i64".to_string()))
        .collect()
}

/// Evaluate one affine edge term at a digit point `z`:
/// `prod W(alpha_i(z)) * prod C_{b_j}(beta_j(z))` as a truncated series.
pub fn eval_edge_term_at_point<'a>(
    net: &BranchNet<'a>,
    term: &AffineEdgeTerm,
    z: &[BigInt],
    len: usize,
) -> Result<F2Series<'a>, String> {
    let ctx = net.ctx;
    let mut prod = F2Series::one(ctx, len);
    for map in &term.ordinary {
        let idx = eval_map_i64(map, z)?;
        let w = net.w(&idx)?;
        prod = prod.mul(&w);
    }
    for (b, map) in &term.quotients {
        let idx = eval_map_i64(map, z)?;
        let c = regular_quotient(net, *b, &idx)?;
        prod = prod.mul(&c);
    }
    Ok(prod)
}

/// Sum a specialized affine edge term over all integer points of a digit
/// box with the given per-axis lengths.  Intended for small reference boxes;
/// the production path converts the sum to complex Gaussian/Poisson-HKZ
/// period integrals instead of enumerating the box.
pub fn sum_edge_term_over_box<'a>(
    net: &BranchNet<'a>,
    term: &AffineEdgeTerm,
    box_spec: &DigitBox,
    len: usize,
) -> Result<F2Series<'a>, String> {
    let ctx: F2Ctx<'a> = net.ctx;
    let mut acc = F2Series::zero(ctx, len);
    let mut z = vec![BigInt::from(0u8); box_spec.axes.len()];
    fn rec<'a>(
        net: &BranchNet<'a>,
        term: &AffineEdgeTerm,
        axes: &[u64],
        axis: usize,
        z: &mut [BigInt],
        len: usize,
        acc: &mut F2Series<'a>,
    ) -> Result<(), String> {
        if axis == axes.len() {
            let val = eval_edge_term_at_point(net, term, z, len)?;
            *acc = acc.add(&val);
            return Ok(());
        }
        for v in 0..axes[axis] {
            z[axis] = BigInt::from(v);
            rec(net, term, axes, axis + 1, z, len, acc)?;
        }
        Ok(())
    }
    rec(net, term, &box_spec.axes, 0, &mut z, len, &mut acc)?;
    Ok(acc)
}

/// Evaluate `Pullback.evaluate D.c (Pullback.total w v z j)` for a single
/// specialized affine edge term at digit point `z`, using the same label
/// order as `external_column_bases`: singles then unordered pairs `(i,j)`
/// with `i > j`.
pub fn eval_external_total_at_point(
    ctx: F2Ctx<'_>,
    term: &AffineEdgeTerm,
    z: &[BigInt],
    external_bases: &[F2mElement],
) -> Result<F2mElement, String> {
    let s0 = term
        .ordinary
        .first()
        .map(|m| m.dim())
        .or_else(|| term.external.first().map(|(m, _)| m.dim()))
        .or_else(|| term.quotients.first().map(|(_, m)| m.dim()))
        .ok_or_else(|| "external total: cannot infer column count".to_string())?;
    if external_bases.len() != s0 + s0.saturating_sub(1) * s0 / 2 {
        return Err("external total: base count mismatch".into());
    }
    let mut singles = vec![BigRational::zero(); s0];
    let mut pairs: Vec<Vec<BigRational>> = (0..s0)
        .map(|i| vec![BigRational::zero(); i])
        .collect();
    for (map, weight) in &term.external {
        if map.dim() != s0 {
            return Err("external total: map dimension mismatch".into());
        }
        let v = map.eval(z)?;
        let sum: BigInt = v.iter().fold(BigInt::zero(), |a, b| a + b);
        for j in 0..s0 {
            let a = BigInt::from(2u8) * &v[j] * &v[j] - &v[j] * &sum;
            singles[j] += weight * BigRational::from_integer(a);
        }
        for i in 0..s0 {
            for j in 0..i {
                let p = &v[i] * &v[j];
                pairs[i][j] += weight * BigRational::from_integer(p);
            }
        }
    }
    let group = (BigInt::one() << ctx.m as usize) - BigInt::one();
    let pow_signed = |base: &F2mElement, e: &BigRational| -> Result<F2mElement, String> {
        if e.denom() != &BigInt::one() {
            return Err("external total: non-integral exponent".into());
        }
        let mut r = e.numer() % &group;
        if r < BigInt::zero() { r += &group; }
        let eu: BigUint = r.to_string().parse().map_err(|_| "bad exponent".to_string())?;
        Ok(ctx.pow(base, &eu))
    };
    let mut acc = ctx.one();
    for j in 0..s0 {
        acc = ctx.mul(&acc, &pow_signed(&external_bases[j], &singles[j])?);
    }
    let mut idx = s0;
    for i in 0..s0 {
        for j in 0..i {
            acc = ctx.mul(&acc, &pow_signed(&external_bases[idx], &pairs[i][j])?);
            idx += 1;
        }
    }
    Ok(acc)
}

/// Evaluate one affine edge term including the Pullback external factor.
pub fn eval_edge_term_at_point_with_external<'a>(
    net: &BranchNet<'a>,
    term: &AffineEdgeTerm,
    z: &[BigInt],
    len: usize,
    external_bases: &[F2mElement],
) -> Result<F2Series<'a>, String> {
    let base = eval_edge_term_at_point(net, term, z, len)?;
    let ext = eval_external_total_at_point(net.ctx, term, z, external_bases)?;
    Ok(base.scale(&ext))
}

/// Sum one specialized affine edge term (with external Pullback units) over
/// a small digit box, returning a truncated formal series.
pub fn sum_edge_term_over_box_with_external<'a>(
    net: &BranchNet<'a>,
    term: &AffineEdgeTerm,
    box_spec: &DigitBox,
    len: usize,
    external_bases: &[F2mElement],
) -> Result<F2Series<'a>, String> {
    let ctx = net.ctx;
    let mut acc = F2Series::zero(ctx, len);
    let mut z = vec![BigInt::from(0u8); box_spec.axes.len()];
    fn rec<'a>(
        net: &BranchNet<'a>,
        term: &AffineEdgeTerm,
        axes: &[u64],
        axis: usize,
        z: &mut [BigInt],
        len: usize,
        external_bases: &[F2mElement],
        acc: &mut F2Series<'a>,
    ) -> Result<(), String> {
        if axis == axes.len() {
            let val = eval_edge_term_at_point_with_external(net, term, z, len, external_bases)?;
            *acc = acc.add(&val);
            return Ok(());
        }
        for v in 0..axes[axis] {
            z[axis] = BigInt::from(v);
            rec(net, term, axes, axis + 1, z, len, external_bases, acc)?;
        }
        Ok(())
    }
    rec(net, term, &box_spec.axes, 0, &mut z, len, external_bases, &mut acc)?;
    Ok(acc)
}

/// Convenience specialization wrapper for a term and a box./// Convenience specialization wrapper for a term and a box.
pub fn specialized_term_for_box(term: &AffineEdgeTerm, bx: &DigitBox) -> Result<AffineEdgeTerm, String> {
    let ordinary = term
        .ordinary
        .iter()
        .map(|m| specialize_for_box(m, bx))
        .collect::<Result<Vec<_>, _>>()?;
    let quotients = term
        .quotients
        .iter()
        .map(|(b, m)| Ok((*b, specialize_for_box(m, bx)?)))
        .collect::<Result<Vec<_>, String>>()?;
    let external = term
        .external
        .iter()
        .map(|(m, w)| Ok((specialize_for_box(m, bx)?, w.clone())))
        .collect::<Result<Vec<_>, String>>()?;
    Ok(AffineEdgeTerm { ordinary, quotients, external })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::binary_ecc::f2m::IrreduciblePoly;
    use crate::cryptanalysis::ecc2k130_l12_columns::build_shifted_columns;
    use crate::cryptanalysis::ecc2k130_l12_digitboxes::partition_digit_boxes;
    use crate::cryptanalysis::ecc2k130_l12_digits::split_odd_digit_chain;
    use crate::cryptanalysis::ecc2k130_l12_edges::build_edge_terms;
    use crate::cryptanalysis::ecc2k130_l12_marks::choose_marks;
    use crate::cryptanalysis::ecc2k130_l12_solve::{
        solve_anchor_series, solve_branch_u_series, AnchorTarget,
    };
    use crate::binary_ecc::f2m::F2mElement;
    use num_traits::Zero;

    #[test]
    fn external_total_factor_matches_pullback_exponents() {
        use crate::binary_ecc::f2m::IrreduciblePoly;
        use crate::cryptanalysis::ecc2k130_l12_vectors::AffineVectorMap;
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let map = AffineVectorMap::new(
            vec![BigInt::from(1u8), BigInt::from(2u8)],
            vec![vec![BigInt::from(3u8), BigInt::from(-1i8)]],
        ).unwrap();
        let term = AffineEdgeTerm {
            ordinary: vec![map.clone()],
            quotients: vec![],
            external: vec![(map, BigRational::one())],
        };
        let z = vec![BigInt::from(2u8)];
        let bases = vec![
            F2mElement::from_bit_positions(&[1, 3], 8),
            F2mElement::from_bit_positions(&[0, 2, 5], 8),
            F2mElement::from_bit_positions(&[2, 4], 8),
        ];
        let got = eval_external_total_at_point(ctx, &term, &z, &bases).unwrap();
        // v = (1+3z, 2-z) = (7,0) at z=2: sum=7, A0=2*49-7*7=49,
        // A1=0, pair=0; bases[1],bases[2] contribute 1.
        let e0 = ctx.pow(&bases[0], &BigUint::from(49u64));
        assert_eq!(got, e0);
        // v = (1, 2) at z = 0: sum = 3, A0 = -1, A1 = 2, pair = 2.
        let map_pair = AffineVectorMap::new(
            vec![BigInt::from(1u8), BigInt::from(2u8)],
            vec![vec![BigInt::from(0u8), BigInt::from(0u8)]],
        ).unwrap();
        let term_pair = AffineEdgeTerm {
            ordinary: vec![map_pair.clone()],
            quotients: vec![],
            external: vec![(map_pair, BigRational::one())],
        };
        let z0 = vec![BigInt::from(0u8)];
        let got_pair = eval_external_total_at_point(ctx, &term_pair, &z0, &bases).unwrap();
        let e_neg1 = ctx.pow(&bases[0], &BigUint::from(254u64));
        let e2 = ctx.pow(&bases[1], &BigUint::from(2u64));
        let e3 = ctx.pow(&bases[2], &BigUint::from(2u64));
        let expected = ctx.mul(&e_neg1, &ctx.mul(&e2, &e3));
        assert_eq!(got_pair, expected);
    }

    #[test]
    fn sums_real_affine_edge_term_over_small_digit_box() {
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let marks = choose_marks(ctx, 2).unwrap();
        let zeta = marks[0].zeta.clone();
        let target = AnchorTarget {
            a: ctx.add(&zeta, &ctx.one()),
            r0: ctx.square(&zeta),
            s: ctx.add(&ctx.square(&zeta), &ctx.one()),
        };
        let len = 3;
        let anchor = solve_anchor_series(ctx, &marks[0], &target, len).unwrap();
        let x1 = ctx.add(&ctx.square(&zeta), &ctx.one());
        let u1 = solve_branch_u_series(
            ctx, &marks[1], false, &zeta, &anchor.u, &anchor.g, &anchor.t, &x1, len,
        )
        .unwrap();
        let net = BranchNet::new(
            ctx,
            anchor.t.clone(),
            anchor.g.clone(),
            vec![anchor.u.clone(), u1, anchor.u.clone(), anchor.u.clone(), anchor.u],
        )
        .unwrap();

        // d=2, B=3, small N=5 -> boxes partition; synthetic columns.
        let mut ctr = 1u64;
        let image = |a: &BigInt, b: &BigInt| -> Option<F2mElement> {
            if a.is_zero() && b.is_zero() { return None; }
            let x = F2mElement::from_biguint(&num_bigint::BigUint::from(ctr), 8);
            ctr = (ctr + 1) % 250 + 1;
            Some(x)
        };
        let cols = build_shifted_columns(2, 3, image).unwrap();
        let chain = split_odd_digit_chain(&num_bigint::BigUint::from(5u8), 3);
        let terms = build_edge_terms(&cols, 2, &chain, true).unwrap();
        let boxes = partition_digit_boxes(&num_bigint::BigUint::from(5u8), 3, 2).unwrap();
        let term0 = specialized_term_for_box(&terms[0], &boxes[0]).unwrap();
        let sum = sum_edge_term_over_box(&net, &term0, &boxes[0], len).unwrap();
        assert_eq!(sum.len(), len);
        let ext_ones = vec![F2mElement::one(8); cols.s0 + cols.s0 * (cols.s0 - 1) / 2];
        let sum_ext = sum_edge_term_over_box_with_external(
            &net, &term0, &boxes[0], len, &ext_ones,
        ).unwrap();
        for i in 0..len {
            assert_eq!(sum.coeff[i], sum_ext.coeff[i], "external-ones coeff {i}");
        }
        // Box 0 for N=5 base3 has axis len 2 (digits 0,1 at place 0).
        assert_eq!(boxes[0].axes, vec![2u64]);
    }
}
