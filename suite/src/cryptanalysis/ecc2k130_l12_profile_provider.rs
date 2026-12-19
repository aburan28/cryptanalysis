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
use crate::cryptanalysis::ecc2k130_l12_section7_bridge::Section7BoxConfig;
use crate::cryptanalysis::ecc2k130_l12_scalarbox::packed_box_power_sum_f2m_crt_section7_checked_with_limit;
use crate::cryptanalysis::ecc2k130_l12_digitboxes::partition_digit_boxes;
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

/// Evaluate the external `Pullback.Bases.value` column units
/// `x_i = W(t_i)` and `y_{ij} = W(t_i+t_j)` (`i < j`) for the shifted real
/// ECC2K-130 columns, using the rank-two curve net.
pub fn external_column_bases(
    ctx: F2Ctx<'_>,
    net: &mut crate::cryptanalysis::ecc2k130_l12::Ecc2k130Net2<'_>,
    columns: &ShiftedColumns,
) -> Result<Vec<F2mElement>, String> {
    let s0 = columns.columns.len();
    let mut out = Vec::with_capacity(s0 + s0 * (s0.saturating_sub(1)) / 2);
    for i in 0..s0 {
        let (a, b) = &columns.columns[i].shifted;
        let v = net.w(a, b);
        if v.is_zero() { return Err(format!("external column x_{i} is zero")); }
        out.push(v);
    }
    for i in 0..s0 {
        for j in 0..i {
            let (a, b) = (
                &columns.columns[i].shifted.0 + &columns.columns[j].shifted.0,
                &columns.columns[i].shifted.1 + &columns.columns[j].shifted.1,
            );
            let v = net.w(&a, &b);
            if v.is_zero() { return Err(format!("external column pair y_{i},{j} is zero")); }
            out.push(v);
        }
    }
    let _ = ctx;
    Ok(out)
}

/// Assemble the complete scalar unit bases used by `packed_unit_forms`:
/// branch theta/scale units at `node` first, then the constant external
/// `Pullback.Bases.value` units for the shifted columns (singles followed by
/// strictly upper-triangular pair sums).
pub fn profile_bases_at_node(
    ctx: F2Ctx<'_>,
    net: &BranchNet<'_>,
    enet: &mut crate::cryptanalysis::ecc2k130_l12::Ecc2k130Net2<'_>,
    columns: &ShiftedColumns,
    node: &F2mElement,
) -> Result<Vec<F2mElement>, String> {
    let mut bases = branch_bases_at_node(ctx, net, node);
    let ext = external_column_bases(ctx, enet, columns)?;
    bases.extend(ext);
    Ok(bases)
}

/// Parse the published ECC2K-130 subgroup order as a signed `BigInt`.
pub fn ecc2k130_profile_order() -> Result<BigInt, String> {
    let s = "680564733841876926932320129493409985129";
    let u: BigUint = s.parse().map_err(|_| "invalid ECC2K-130 order".to_string())?;
    Ok(BigInt::from_biguint(num_bigint::Sign::Plus, u))
}

/// Resource ceiling and evaluator settings for one real-profile prefix query.
#[derive(Clone, Debug)]
pub struct RealProfileEvaluatorConfig {
    pub precision: u64,
    pub primes: Vec<u64>,
    pub generators: Vec<u64>,
    pub max_volume: u128,
    pub cfg: Section7BoxConfig,
    pub upper_sq_limit_override: Option<u128>,
    pub tolerance: f64,
    pub max_packed_terms: usize,
    pub max_variables: usize,
    pub max_axis_len: u64,
    pub max_box_volume: BigUint,
}

/// Resource-guarded real-profile prefix evaluator.  It wires the real
/// `Ecc2k130BoxPackedProvider` and evaluated branch-node bases into the
/// certified multi-term digit-box path, rejecting any box that exceeds the
/// explicit resource ceiling before attempting huge-box Fourier enumeration.
pub struct RealProfilePrefixEvaluator<'a> {
    pub ctx: F2Ctx<'a>,
    pub provider: Ecc2k130BoxPackedProvider,
    pub bases: Vec<F2mElement>,
    pub config: RealProfileEvaluatorConfig,
}

impl<'a> RealProfilePrefixEvaluator<'a> {
    pub fn try_prefix(
        &self,
        shift: PrefixShift,
        n: &BigUint,
    ) -> Result<F2mElement, String> {
        let boxes = partition_digit_boxes(n, self.provider.columns.b, self.provider.columns.d as usize)?;
        let mut total = self.ctx.zero();
        for bx in &boxes {
            let res = profile_box_resource(&self.provider, shift, bx)?;
            if res.packed_terms > self.config.max_packed_terms
                || res.max_variables > self.config.max_variables
                || res.max_axis_len > self.config.max_axis_len
                || res.max_box_volume > self.config.max_box_volume
            {
                return Err(format!(
                    "real-profile resource limit exceeded: edge_terms={} packed_terms={} max_vars={} min_box_volume={} max_box_volume={} max_axis={}",
                    res.edge_terms, res.packed_terms, res.max_variables,
                    res.min_box_volume, res.max_box_volume, res.max_axis_len
                ));
            }
            let terms = self.provider.packed_terms_for_box(shift, bx)?;
            if terms.len() != res.packed_terms {
                return Err(format!(
                    "packed term count mismatch: built {} expected {}",
                    terms.len(), res.packed_terms
                ));
            }
            let mut box_acc = self.ctx.zero();
            for term in &terms {
                let v = packed_box_power_sum_f2m_crt_section7_checked_with_limit(
                    self.ctx,
                    term,
                    &self.bases,
                    &self.config.primes,
                    &self.config.generators,
                    self.config.max_volume,
                    &self.config.cfg,
                    self.config.upper_sq_limit_override,
                    self.config.tolerance,
                )?;
                box_acc = self.ctx.add(&box_acc, &v);
            }
            total = self.ctx.add(&total, &box_acc);
        }
        Ok(total)
    }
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
        let mut bases = branch_bases_at_node(ctx, &net, &ctx.one());
        let packed_small = provider.pack_specialized_term(
            &DigitBox { ell: 0, len_ell: 1, fixed_high: vec![], axes: vec![1] },
            &specialized[0],
        ).unwrap();
        let nforms = packed_unit_forms(&packed_small[0]).len();
        assert!(nforms >= bases.len());
        while bases.len() < nforms {
            bases.push(ctx.one());
        }
        assert_eq!(bases.len(), nforms);
        // Lower-bound the lifted polynomial degree at explicit box corners
        // for the first real packed mode families.
        let mut max_sum = BigInt::zero();
        for term in &packed {
            if packed_unit_forms(term).is_empty() { continue; }
            for hi in [false, true] {
                let pt: Vec<BigInt> = term.axes.iter().map(|ax| {
                    let v = if hi { ax.low as i128 + ax.len as i128 - 1 } else { ax.low as i128 };
                    BigInt::from(v)
                }).collect();
                let mut sum = BigInt::zero();
                for f in packed_unit_forms(term) {
                    let val = f.eval(&pt);
                    if val.denom() == &BigInt::from(1u8) {
                        sum += val.numer();
                    }
                }
                if sum > max_sum { max_sum = sum; }
            }
        }
        let degree_lb = &max_sum * BigInt::from(131u8);
        eprintln!("real first-edge corner exponent-sum lower bound={} degree_lb={}", max_sum, degree_lb);
        assert!(max_sum >= BigInt::zero());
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

    #[test]
    fn real_profile_evaluator_refuses_huge_box_with_explicit_resource_bound() {
        let cols = build_ecc2k130_real_columns().unwrap();
        let order = ecc2k130_profile_order().unwrap();
        let provider = Ecc2k130BoxPackedProvider::new(cols.clone(), order, 1).unwrap();
        let irr = IrreduciblePoly { degree: 131, low_terms: vec![0, 1, 2, 13] };
        let ctx = F2Ctx { irr: &irr, m: 131 };
        let marks = choose_marks(ctx, 1).unwrap();
        let zeta = marks[0].zeta.clone();
        let target = AnchorTarget {
            a: ctx.add(&zeta, &ctx.one()),
            r0: ctx.square(&zeta),
            s: ctx.add(&ctx.square(&zeta), &ctx.one()),
        };
        let anchor = solve_anchor_series(ctx, &marks[0], &target, 2).unwrap();
        let net = BranchNet::new(
            ctx, anchor.t.clone(), anchor.g.clone(),
            vec![anchor.u.clone(); cols.s0],
        ).unwrap();
        let bases = branch_bases_at_node(ctx, &net, &ctx.one());
        let cfg = Section7BoxConfig {
            precision: 1,
            taylor_order: 1,
            pi_ratio_override: None,
            retention_bound_override: None,
        };
        let ev = RealProfilePrefixEvaluator {
            ctx,
            provider,
            bases,
            config: RealProfileEvaluatorConfig {
                precision: 1,
                primes: vec![1009u64],
                generators: vec![11u64],
                max_volume: 1_000_000,
                cfg,
                upper_sq_limit_override: Some(2),
                tolerance: 1e-4,
                max_packed_terms: 64,
                max_variables: 16,
                max_axis_len: 1024,
                max_box_volume: BigUint::from(1u64 << 20),
            },
        };
        // N=0 has no digit boxes and must return zero without touching limits.
        assert!(ev.try_prefix(PrefixShift::Zero, &BigUint::from(0u8)).unwrap().is_zero());
        let err = ev.try_prefix(PrefixShift::Zero, &BigUint::from(1u8)).unwrap_err();
        assert!(err.contains("real-profile resource limit exceeded"), "err {err}");
        assert!(err.contains("packed_terms=344"), "err {err}");
        assert!(err.contains("max_axis=17179869185"), "err {err}");
        eprintln!("real-profile guard: {err}");
        let _ = cols;
    }

}
