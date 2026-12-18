//! Curve-specific Section 5/6 packed-term provider for the ECC2K-130 profile.
//!
//! Given the real shifted columns and subgroup order, this module builds the
//! Section 5.3 edge terms for either Section 4.6 prefix shift, specializes
//! them to one `DigitBox`, and expands every regular-quotient factor through
//! its four Section 6.2 mode families into `PackedTerm`s.  It also evaluates
//! the branch-net series at a scalar interpolation node to supply the bases
//! matching `packed_unit_forms`.

use num_bigint::{BigInt, BigUint};
use num_traits::Zero;

use crate::binary_ecc::f2m::F2mElement;
use crate::cryptanalysis::ecc2k130_l12::F2Ctx;
use crate::cryptanalysis::ecc2k130_l12_branch::BranchNet;
use crate::cryptanalysis::ecc2k130_l12_columns::ShiftedColumns;
use crate::cryptanalysis::ecc2k130_l12_digitboxes::{
    specialize_edge_terms_for_box, DigitBox,
};
use crate::cryptanalysis::ecc2k130_l12_edges::{
    build_edge_terms, AffineEdgeTerm,
};
use crate::cryptanalysis::ecc2k130_l12_digits::split_odd_digit_chain;
use crate::cryptanalysis::ecc2k130_l12_pack::{
    pack_edge_term, PackedTerm, QuotientMode,
};
use crate::cryptanalysis::ecc2k130_l12_prefix::PrefixShift;
use crate::cryptanalysis::ecc2k130_l12_qexpansion::LtSign;
use crate::cryptanalysis::ecc2k130_l12_series::{lambda_t, F2Series};

/// Deterministic expansion of all four regular-quotient mode choices at
/// each quotient factor: `Gb` with `eta=0`, `Gb` with `eta=1`, `Lt+`, `Lt-`.
pub fn quotient_mode_combinations(count: usize) -> Result<Vec<Vec<QuotientMode>>, String> {
    if count > 6 {
        return Err(format!("quotient mode expansion too large for {count} factors"));
    }
    let choices = [
        QuotientMode::Gb { eta: 0 },
        QuotientMode::Gb { eta: 1 },
        QuotientMode::Lt { sign: LtSign::Plus },
        QuotientMode::Lt { sign: LtSign::Minus },
    ];
    let mut out = vec![Vec::new()];
    for _ in 0..count {
        let mut next = Vec::with_capacity(out.len() * choices.len());
        for prefix in &out {
            for choice in choices {
                let mut v = prefix.clone();
                v.push(choice);
                next.push(v);
            }
        }
        out = next;
    }
    Ok(out)
}

/// Curve-specific packed-term provider for one ECC2K-130 profile instance.
pub struct Ecc2k130BoxPackedProvider {
    pub columns: ShiftedColumns,
    pub order: BigInt,
    pub terms_zero: Vec<AffineEdgeTerm>,
    pub terms_minus_e2: Vec<AffineEdgeTerm>,
    pub k0: i64,
}

impl Ecc2k130BoxPackedProvider {
    pub fn new(
        columns: ShiftedColumns,
        order: BigInt,
        k0: i64,
    ) -> Result<Self, String> {
        if k0 < 0 { return Err("K0 must be nonnegative".into()); }
        let chain = split_odd_digit_chain(&order.magnitude(), columns.b);
        let terms_zero = build_edge_terms(&columns, columns.d, &chain, false)?;
        let terms_minus_e2 = build_edge_terms(&columns, columns.d, &chain, true)?;
        Ok(Self { columns, order, terms_zero, terms_minus_e2, k0 })
    }

    pub fn edge_terms_for_shift(&self, shift: PrefixShift) -> &[AffineEdgeTerm] {
        match shift {
            PrefixShift::Zero => &self.terms_zero,
            PrefixShift::MinusE2 => &self.terms_minus_e2,
        }
    }

    /// Specialize all Section 5.3 edge terms to one digit box.
    pub fn specialized_terms_for_box(
        &self,
        shift: PrefixShift,
        bx: &DigitBox,
    ) -> Result<Vec<AffineEdgeTerm>, String> {
        specialize_edge_terms_for_box(self.edge_terms_for_shift(shift), bx)
    }

    /// Expand all four regular-quotient mode choices of one specialized term
    /// into packed Section 6.2 terms.
    pub fn pack_specialized_term(
        &self,
        bx: &DigitBox,
        term: &AffineEdgeTerm,
    ) -> Result<Vec<PackedTerm>, String> {
        let modes = quotient_mode_combinations(term.quotients.len())?;
        let mut out = Vec::with_capacity(modes.len());
        for mode in &modes {
            out.push(pack_edge_term(
                self.columns.s0,
                &bx.axes,
                self.k0,
                self.columns.b,
                term,
                mode,
            )?);
        }
        Ok(out)
    }

    /// Full packed-term set for one digit box and prefix shift.
    pub fn packed_terms_for_box(
        &self,
        shift: PrefixShift,
        bx: &DigitBox,
    ) -> Result<Vec<PackedTerm>, String> {
        let terms = self.specialized_terms_for_box(shift, bx)?;
        let mut out = Vec::new();
        for term in &terms {
            out.extend(self.pack_specialized_term(bx, term)?);
        }
        Ok(out)
    }
}

fn eval_series_at<'a>(ctx: F2Ctx<'a>, f: &F2Series<'a>, x: &F2mElement) -> F2mElement {
    let mut acc = ctx.zero();
    for c in f.coeff.iter().rev() {
        acc = ctx.mul(&acc, x);
        acc = ctx.add(&acc, c);
    }
    acc
}

/// Branch-net scalar bases at an interpolation node, in exactly the order
/// used by `packed_unit_forms` / `ScalarLift`:
/// `t, g, U_0.., theta_0.., theta_{ij}(i>j), lambda_t(t)`.
pub fn branch_bases_at_node(
    ctx: F2Ctx<'_>,
    net: &BranchNet<'_>,
    node: &F2mElement,
) -> Vec<F2mElement> {
    let mut out = Vec::new();
    out.push(eval_series_at(ctx, &net.t, node));
    out.push(eval_series_at(ctx, &net.g, node));
    for u in &net.u {
        out.push(eval_series_at(ctx, u, node));
    }
    for th in &net.theta {
        out.push(eval_series_at(ctx, th, node));
    }
    for row in &net.theta_pairs {
        for th in row {
            out.push(eval_series_at(ctx, th, node));
        }
    }
    let lam = lambda_t(&net.t);
    out.push(eval_series_at(ctx, &lam, node));
    out
}

/// Explicit resource accounting for one real-profile digit box before any
/// expensive scalar-box / Section 7 evaluation is attempted.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ProfileBoxResource {
    pub edge_terms: usize,
    pub packed_terms: usize,
    pub max_variables: usize,
    pub min_box_volume: BigUint,
    pub max_box_volume: BigUint,
    pub max_axis_len: u64,
}

/// Compute exact combinatorial resource bounds for a digit box without
/// materializing the packed terms.  Each ordinary factor adds one theta-index
/// axis of length `2K0+2`; each quotient factor picks one of four modes.
pub fn profile_box_resource(
    provider: &Ecc2k130BoxPackedProvider,
    shift: PrefixShift,
    bx: &DigitBox,
) -> Result<ProfileBoxResource, String> {
    let terms = provider.specialized_terms_for_box(shift, bx)?;
    let k0 = provider.k0;
    if k0 < 0 { return Err("K0 must be nonnegative".into()); }
    let digit_vars = bx.axes.len();
    let ordinary_len = (2 * k0 + 2) as u64;
    let digit_vol = bx.axes.iter().fold(BigUint::from(1u8), |a, &l| a * BigUint::from(l));
    let mut packed_terms = 0usize;
    let mut max_variables = 0usize;
    let mut min_vol: Option<BigUint> = None;
    let mut max_vol: Option<BigUint> = None;
    let mut max_axis = 0u64;
    for term in &terms {
        let q = term.quotients.len();
        let modes = 4usize.checked_pow(q as u32)
            .ok_or_else(|| "quotient mode count overflow".to_string())?;
        packed_terms += modes;
        let vars = digit_vars + term.ordinary.len() + 3 * q;
        max_variables = max_variables.max(vars);
        // Base volume from digit axes and ordinary theta axes.
        let mut base = digit_vol.clone();
        for _ in 0..term.ordinary.len() {
            base *= BigUint::from(ordinary_len);
        }
        if ordinary_len > max_axis { max_axis = ordinary_len; }
        // One representative mode volume: for the product over q quotient
        // factors, Gb has the huge b axis while Lt has only K0-dependent axes.
        let gb_extra = BigUint::from((k0 + 1) as u64)
            * BigUint::from((k0 + 1) as u64)
            * BigUint::from(provider.columns.b);
        let lt_vol = BigUint::from(ordinary_len)
            * BigUint::from(k0.max(1) as u64)
            * BigUint::from((k0 + 1) as u64);
        let term_min = &base * lt_vol.pow(q as u32);
        let term_max = &base * gb_extra.pow(q as u32);
        min_vol = Some(match min_vol { Some(v) => v.min(term_min), None => term_min });
        max_vol = Some(match max_vol { Some(v) => v.max(term_max), None => term_max });
        if provider.columns.b > max_axis { max_axis = provider.columns.b; }
    }
    Ok(ProfileBoxResource {
        edge_terms: terms.len(),
        packed_terms,
        max_variables,
        min_box_volume: min_vol.unwrap_or_else(BigUint::zero),
        max_box_volume: max_vol.unwrap_or_else(BigUint::zero),
        max_axis_len: max_axis,
    })
}

/// Parse the published ECC2K-130 subgroup order as a signed `BigInt`.
pub fn ecc2k130_profile_order() -> Result<BigInt, String> {
    let s = "680564733841876926932320129493409985129";
    let u: BigUint = s.parse().map_err(|_| "invalid ECC2K-130 order".to_string())?;
    Ok(BigInt::from_biguint(num_bigint::Sign::Plus, u))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::ecc2k130_l12_digitboxes::partition_digit_boxes;
    use crate::cryptanalysis::ecc2k130_l12_real_columns::build_ecc2k130_real_columns;
    use crate::cryptanalysis::ecc2k130_l12_scalar_crt::packed_unit_forms;
    use crate::binary_ecc::f2m::IrreduciblePoly;
    use crate::cryptanalysis::ecc2k130_l12_marks::choose_marks;
    use crate::cryptanalysis::ecc2k130_l12_solve::{solve_anchor_series, AnchorTarget};

    #[test]
    fn profile_provider_builds_real_box_packed_terms_and_branch_bases() {
        let cols = build_ecc2k130_real_columns().unwrap();
        let order = ecc2k130_profile_order().unwrap();
        let provider = Ecc2k130BoxPackedProvider::new(cols.clone(), order, 1).unwrap();
        let boxes = partition_digit_boxes(&BigUint::from(1u8), cols.b, cols.d as usize).unwrap();
        assert_eq!(boxes.len(), 1);
        let specialized = provider.specialized_terms_for_box(PrefixShift::Zero, &boxes[0]).unwrap();
        assert_eq!(specialized.len(), provider.terms_zero.len());
        assert_eq!(specialized[0].ordinary[0].vars(), boxes[0].axes.len());
        // Pack the first real edge term across all four quotient modes.
        let packed = provider.pack_specialized_term(&boxes[0], &specialized[0]).unwrap();
        let expected_modes = 4usize.pow(specialized[0].quotients.len() as u32);
        assert_eq!(packed.len(), expected_modes);

        // Verify branch bases align with the packed unit-forms order on a
        // small branch net (same field ordering/contract).
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let marks = choose_marks(ctx, 1).unwrap();
        let zeta = marks[0].zeta.clone();
        let target = AnchorTarget {
            a: ctx.add(&zeta, &ctx.one()),
            r0: ctx.square(&zeta),
            s: ctx.add(&ctx.square(&zeta), &ctx.one()),
        };
        let len = 3;
        let anchor = solve_anchor_series(ctx, &marks[0], &target, len).unwrap();
        let u11 = vec![anchor.u.clone(); provider.columns.s0];
        let net = BranchNet::new(ctx, anchor.t.clone(), anchor.g.clone(), u11).unwrap();
        let bases = branch_bases_at_node(ctx, &net, &ctx.one());
        let packed_small = provider.pack_specialized_term(
            &DigitBox { ell: 0, len_ell: 1, fixed_high: vec![], axes: vec![1] },
            &specialized[0],
        ).unwrap();
        let nforms = packed_unit_forms(&packed_small[0]).len();
        assert_eq!(bases.len(), nforms);
    }
    #[test]
    fn real_profile_digit_box_resource_accounting_documents_barrier() {
        let cols = build_ecc2k130_real_columns().unwrap();
        let order = ecc2k130_profile_order().unwrap();
        let provider = Ecc2k130BoxPackedProvider::new(cols.clone(), order, 1).unwrap();
        let boxes = partition_digit_boxes(&BigUint::from(1u8), cols.b, cols.d as usize).unwrap();
        let rep = profile_box_resource(&provider, PrefixShift::Zero, &boxes[0]).unwrap();
        let prod = boxes[0].volume();
        assert_eq!(rep.edge_terms, provider.terms_zero.len());
        assert!(rep.packed_terms > rep.edge_terms, "expected quotient mode multiplication");
        assert!(rep.max_axis_len == cols.b, "Gb modes include radix axis B");
        assert!(rep.max_box_volume > rep.min_box_volume);
        assert!(rep.min_box_volume > prod);
        eprintln!(
            "real profile resource(N=1,Zero): edge_terms={} packed_terms={} max_vars={} min_box_volume={} max_box_volume={} max_axis={}",
            rep.edge_terms, rep.packed_terms, rep.max_variables,
            rep.min_box_volume, rep.max_box_volume, rep.max_axis_len
        );
    }

}
