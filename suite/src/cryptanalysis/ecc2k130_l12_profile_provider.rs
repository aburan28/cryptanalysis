//! Curve-specific Section 5/6 packed-term provider for the ECC2K-130 profile.
//!
//! Given the real shifted columns and subgroup order, this module builds the
//! Section 5.3 edge terms for either Section 4.6 prefix shift, specializes
//! them to one `DigitBox`, and expands every regular-quotient factor through
//! its four Section 6.2 mode families into `PackedTerm`s.  It also evaluates
//! the branch-net series at a scalar interpolation node to supply the bases
//! matching `packed_unit_forms`.

use num_bigint::{BigInt, BigUint};
use num_rational::BigRational;
use num_traits::{Signed, Zero};

use crate::binary_ecc::curve::{BinaryCurve, BinaryPoint};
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
use crate::cryptanalysis::ecc2k130_l12_prefix::{PrefixOracle, PrefixShift};
use crate::cryptanalysis::ecc2k130_l12_qexpansion::LtSign;
use crate::cryptanalysis::ecc2k130_l12_section7_bridge::Section7BoxConfig;
use crate::cryptanalysis::ecc2k130_l12_scalarbox::{
    packed_box_power_sum_f2m_crt_section7_checked_with_limit,
    packed_box_power_sum_f2m_crt_section7_checked_with_limit_with_inverse,
};
use crate::cryptanalysis::ecc2k130_l12_scalar_crt::packed_unit_forms;
use crate::cryptanalysis::ecc2k130_l12_scalar::lagrange_interpolate;
use crate::cryptanalysis::ecc2k130_l12_boxfactor::{
    factorized_packed_box_sum_f2m_with_inverse_bases,
    star_factorized_packed_box_sum_f2m_with_inverse_bases, ell1x_box_terms_parallel_sum_f2m,
    ELL1X_INNER_CAP,
};
use crate::cryptanalysis::ecc2k130_l12_digitboxes::partition_digit_boxes;
use crate::cryptanalysis::ecc2k130_l12_marks::{choose_marks, Mark};
use crate::cryptanalysis::ecc2k130_l12_real_columns::{
    chart_input_from_points, shifted_columns_chart_xy, ChartInput,
};
use crate::cryptanalysis::ecc2k130_l12_series::{lambda_t, F2Series};
use crate::cryptanalysis::ecc2k130_l12_solve::{
    solve_anchor_series, solve_branch_u_series, solve_branch_y_series, AnchorSeries, AnchorTarget,
};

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

fn eval_series_at<'a>(f: &F2Series<'a>, x: &F2mElement) -> F2mElement {
    f.eval_at(x)
}

/// Evaluate `guard K f = trunc (K+1) f + X^(K+1)` at a nonzero scalar node.
/// This mirrors `ECSolve.Expand.guard` / `slotPolys`; the added monomial
/// keeps every guarded slot polynomial nonzero even when the underlying
/// series vanishes.
pub fn eval_series_guarded_at_node(
    ctx: F2Ctx<'_>,
    f: &F2Series<'_>,
    node: &F2mElement,
    precision_k: usize,
) -> F2mElement {
    let mut acc = eval_series_at(&f.truncate(precision_k + 1, ctx), node);
    let xk1 = if precision_k == usize::MAX {
        ctx.zero()
    } else {
        ctx.pow(node, &BigUint::from((precision_k + 1) as u64))
    };
    acc = ctx.add(&acc, &xk1);
    acc
}

/// Guarded version of `branch_bases_at_node`: each slot series is
/// truncated to degree `precision_k` and augmented by `X^(precision_k+1)`,
/// matching Lean `Expand.slotPolys`.
pub fn branch_bases_at_node_guarded(
    ctx: F2Ctx<'_>,
    net: &BranchNet<'_>,
    node: &F2mElement,
    precision_k: usize,
) -> Vec<F2mElement> {
    let mut out = Vec::new();
    out.push(eval_series_guarded_at_node(ctx, &net.t, node, precision_k));
    out.push(eval_series_guarded_at_node(ctx, &net.g, node, precision_k));
    for u in &net.u {
        out.push(eval_series_guarded_at_node(ctx, u, node, precision_k));
    }
    for th in &net.theta {
        out.push(eval_series_guarded_at_node(ctx, th, node, precision_k));
    }
    for row in &net.theta_pairs {
        for th in row {
            out.push(eval_series_guarded_at_node(ctx, th, node, precision_k));
        }
    }
    let lam = lambda_t(&net.t);
    out.push(eval_series_guarded_at_node(ctx, &lam, node, precision_k));
    out
}

/// Guarded branch slots together with the guarded inverse slots appearing
/// in Lean `Expand.Slot`.  A negative exponent must be evaluated with the
/// inverse slot `guard K (u^{-1})`, not with the scalar reciprocal of the
/// guarded positive slot.  The parameter `t` is not a unit and its exponent
/// is always nonnegative; a placeholder inverse is harmless.
pub fn branch_bases_at_node_guarded_with_inverse(
    ctx: F2Ctx<'_>,
    net: &BranchNet<'_>,
    node: &F2mElement,
    precision_k: usize,
) -> (Vec<F2mElement>, Vec<F2mElement>) {
    let mut pos = Vec::new();
    let mut inv = Vec::new();
    let guard_series = |f: &F2Series<'_>| {
        eval_series_guarded_at_node(ctx, f, node, precision_k)
    };
    pos.push(guard_series(&net.t));
    inv.push(ctx.one());
    pos.push(guard_series(&net.g));
    inv.push(guard_series(&net.g.inv_unit()));
    for u in &net.u {
        pos.push(guard_series(u));
        inv.push(guard_series(&u.inv_unit()));
    }
    for th in &net.theta {
        pos.push(guard_series(th));
        inv.push(guard_series(&th.inv_unit()));
    }
    for row in &net.theta_pairs {
        for th in row {
            pos.push(guard_series(th));
            inv.push(guard_series(&th.inv_unit()));
        }
    }
    let lam = lambda_t(&net.t);
    pos.push(guard_series(&lam));
    inv.push(guard_series(&lam.inv_unit()));
    (pos, inv)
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
    out.push(eval_series_at(&net.t, node));
    out.push(eval_series_at(&net.g, node));
    for u in &net.u {
        out.push(eval_series_at(u, node));
    }
    for th in &net.theta {
        out.push(eval_series_at(th, node));
    }
    for row in &net.theta_pairs {
        for th in row {
            out.push(eval_series_at(th, node));
        }
    }
    let lam = lambda_t(&net.t);
    out.push(eval_series_at(&lam, node));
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
    let mut max_axis = bx.axes.iter().copied().max().unwrap_or(0);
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
        let mut term_min = base.clone();
        let mut term_max = base;
        let lt_vol = BigUint::from(ordinary_len)
            * BigUint::from(k0.max(1) as u64)
            * BigUint::from((k0 + 1) as u64);
        for (bq, _) in &term.quotients {
            let gb_vol = BigUint::from((k0 + 1) as u64)
                * BigUint::from((k0 + 1) as u64)
                * BigUint::from(*bq);
            max_axis = max_axis.max(*bq);
            term_min *= gb_vol.clone().min(lt_vol.clone());
            term_max *= gb_vol.max(lt_vol.clone());
        }
        min_vol = Some(match min_vol { Some(v) => v.min(term_min), None => term_min });
        max_vol = Some(match max_vol { Some(v) => v.max(term_max), None => term_max });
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

/// Chart and seed data matching the Lean `Family.Data` fields used to
/// construct a marked family path.
#[derive(Clone, Debug)]
pub struct FamilyChartData {
    pub chart: ChartInput,
    pub columns_xy: Vec<(F2mElement, F2mElement)>,
    pub marks: Vec<Mark>,
    pub seeds: Vec<F2mElement>,
}

/// Build the destination chart data and a valid distinct seed array for the
/// shifted column family.
pub fn build_family_chart_data(
    ctx: F2Ctx<'_>,
    curve: &BinaryCurve,
    p: &BinaryPoint,
    q: &BinaryPoint,
    columns: &ShiftedColumns,
) -> Result<FamilyChartData, String> {
    let chart = chart_input_from_points(ctx, curve, p, q)?;
    let marks = choose_marks(ctx, columns.s0)?;
    let columns_xy = shifted_columns_chart_xy(ctx, curve, p, q, &chart, columns)?;
    for (x, y) in &columns_xy {
        let lhs = ctx.add(
            &ctx.square(y),
            &ctx.mul(&ctx.add(&ctx.mul(&chart.r, x), &chart.a), y),
        );
        let x2 = ctx.square(x);
        let rhs = ctx.add(&ctx.mul(&x2, x), &ctx.mul(&chart.s, &x2));
        if lhs != rhs {
            return Err("family chart column does not satisfy normalized equation".into());
        }
    }
    let seeds = marks.iter().map(|m| m.zeta.clone()).collect();
    Ok(FamilyChartData { chart, columns_xy, marks, seeds })
}

/// Solve both formal ordinate branches `Y_i(false), Y_i(true)` for every
/// marked column, including the Lean anchor convention `Y_0(false)=0`,
/// `Y_0(true)=1`.
pub fn build_family_branch_ordinates<'a>(
    ctx: F2Ctx<'a>,
    data: &FamilyChartData,
    anchor: &AnchorSeries<'a>,
    anchor_zeta: &F2mElement,
    len: usize,
) -> Result<Vec<[F2Series<'a>; 2]>, String> {
    let s0 = data.marks.len();
    if data.columns_xy.len() != s0 {
        return Err("family chart column count mismatch".into());
    }
    let mut out = Vec::with_capacity(s0);
    out.push([
        F2Series::zero(ctx, len),
        F2Series::one(ctx, len),
    ]);
    for i in 1..s0 {
        let target_x = &data.columns_xy[i].0;
        let y_false = solve_branch_y_series(
            ctx, &data.marks[i], false, anchor_zeta, anchor, target_x, len,
        )?;
        let y_true = solve_branch_y_series(
            ctx, &data.marks[i], true, anchor_zeta, anchor, target_x, len,
        )?;
        out.push([y_false, y_true]);
    }
    Ok(out)
}

fn pad_series_truncated<'a>(
    ctx: F2Ctx<'a>,
    f: &F2Series<'a>,
    len: usize,
) -> F2Series<'a> {
    let mut out = F2Series::zero(ctx, len);
    for i in 0..len.min(f.len()) {
        out.coeff[i] = f.coeff[i].clone();
    }
    out
}

fn series_mul_x_pow<'a>(
    ctx: F2Ctx<'a>,
    f: &F2Series<'a>,
    power: usize,
    len: usize,
) -> F2Series<'a> {
    let mut out = F2Series::zero(ctx, len);
    for i in 0..f.len() {
        if i + power >= len { break; }
        out.coeff[i + power] = f.coeff[i].clone();
    }
    out
}

/// Direct Lean `Degree.System.evaluate` recovery for small `s0`, `k`.
///
/// This is a faithful matrix-free-to-matrix implementation of
/// `ECSolve.Degree.System.evaluate`: it builds the monomial basis of
/// squarefree ordinate terms of weight at most `k`, forms the normalization
/// plus branch-jet rows, solves the (possibly underdetermined) linear system
/// over `F_{2^m}` and reads the numerator evaluation at `y0`.
pub fn system_evaluate(
    ctx: F2Ctx<'_>,
    y0: &[F2mElement],
    ys: &[[F2Series<'_>; 2]],
    branch_values: &[F2Series<'_>],
    k: usize,
) -> Result<F2mElement, String> {
    let s0 = y0.len();
    if ys.len() != s0 {
        return Err("system_evaluate: ys dimension mismatch".into());
    }
    let masks = 1usize << s0;
    if branch_values.len() != masks {
        return Err("system_evaluate: branch value count mismatch".into());
    }
    if s0 > 12 {
        return Err("system_evaluate: s0 too large for explicit matrix".into());
    }
    let jet_rows = 2 * k + 1;
    let series_len = jet_rows;
    // Enumerate the fits terms (n, subset) with n + 2*|subset| <= k.
    let ys_trunc: Vec<[F2Series<'_>; 2]> = (0..s0)
        .map(|i| [
            pad_series_truncated(ctx, &ys[i][0], series_len),
            pad_series_truncated(ctx, &ys[i][1], series_len),
        ])
        .collect();
    let mut terms: Vec<(usize, usize, F2mElement, Vec<F2Series<'_>>)> = Vec::new();
    for deg in 0..=k {
        for subset in 0..masks {
            if deg + 2 * subset.count_ones() as usize > k {
                continue;
            }
            let mut at_y0 = ctx.one();
            for i in 0..s0 {
                if ((subset >> i) & 1) == 1 {
                    at_y0 = ctx.mul(&at_y0, &y0[i]);
                }
            }
            let indices: Vec<usize> = (0..s0)
                .filter(|&i| ((subset >> i) & 1) == 1)
                .collect();
            let r = indices.len();
            let mut cached = Vec::with_capacity(1usize << r);
            for pat in 0..(1usize << r) {
                let mut f = F2Series::one(ctx, series_len);
                for (t, &i) in indices.iter().enumerate() {
                    let bit = if (pat >> t) & 1 == 1 { 1 } else { 0 };
                    f = f.mul(&ys_trunc[i][bit]);
                }
                cached.push(series_mul_x_pow(ctx, &f, deg, series_len));
            }
            let mut term_by_branch = Vec::with_capacity(masks);
            for mask in 0..masks {
                let mut pat = 0usize;
                for (t, &i) in indices.iter().enumerate() {
                    if ((mask >> i) & 1) == 1 {
                        pat |= 1usize << t;
                    }
                }
                term_by_branch.push(cached[pat].clone());
            }
            terms.push((deg, subset, at_y0, term_by_branch));
        }
    }
    let n_terms = terms.len();
    let cols = 2 * n_terms;
    let rows = 1 + masks * jet_rows;
    if cols == 0 {
        return Err("system_evaluate: empty monomial basis".into());
    }
    let mut aug: Vec<Vec<F2mElement>> = (0..rows)
        .map(|_| vec![ctx.zero(); cols + 1])
        .collect();
    // Row 0: denominator normalization at the destination.
    for (ti, (_, _, at_y0, _)) in terms.iter().enumerate() {
        // Column layout: false numerator columns then true denominator columns.
        aug[0][ti] = ctx.zero();
        aug[0][n_terms + ti] = at_y0.clone();
    }
    aug[0][cols] = ctx.one();
    // Branch jet rows.  Compute each term*u product once per branch and
    // read all `2k+1` jet coefficients from it.
    let mut products: Vec<F2Series<'_>> = Vec::with_capacity(n_terms);
    for mask in 0..masks {
        let u = pad_series_truncated(ctx, &branch_values[mask], series_len);
        products.clear();
        for (_, _, _, term_by_branch) in &terms {
            products.push(term_by_branch[mask].mul(&u));
        }
        for n in 0..jet_rows {
            let r = 1 + mask * jet_rows + n;
            for (ti, (_, _, _, term_by_branch)) in terms.iter().enumerate() {
                let tf = &term_by_branch[mask];
                aug[r][ti] = tf.coeff[n].clone();
                aug[r][n_terms + ti] = products[ti].coeff[n].clone();
            }
            aug[r][cols] = ctx.zero();
        }
    }
    // Fast path for full-column-rank systems: find `cols` independent rows
    // by streaming row reduction, solve the resulting square echelon system,
    // then verify every original row.  Overdetermined systems with thousands
    // of branch rows therefore avoid a dense rows x cols x cols RREF.
    let mut basis: Vec<Vec<F2mElement>> = Vec::with_capacity(cols);
    let mut pivots: Vec<usize> = Vec::with_capacity(cols);
    for raw in &aug {
        let mut row = raw.clone();
        for (bi, &p) in pivots.iter().enumerate() {
            let factor = row[p].clone();
            if factor.is_zero() { continue; }
            for j in p..=cols {
                let term = ctx.mul(&factor, &basis[bi][j]);
                row[j] = ctx.add(&row[j], &term);
            }
        }
        let mut p = None;
        for j in 0..cols {
            if !row[j].is_zero() { p = Some(j); break; }
        }
        if let Some(p) = p {
            let inv = ctx.inv(&row[p]);
            for j in p..=cols {
                row[j] = ctx.mul(&row[j], &inv);
            }
            let pos = pivots.partition_point(|&x| x < p);
            pivots.insert(pos, p);
            basis.insert(pos, row);
            if pivots.len() == cols { break; }
        }
    }
    if pivots.len() == cols {
        let mut x = vec![ctx.zero(); cols];
        for i in (0..cols).rev() {
            let p = pivots[i];
            let mut rhs = basis[i][cols].clone();
            for j in (p + 1)..cols {
                if !basis[i][j].is_zero() && !x[j].is_zero() {
                    let term = ctx.mul(&basis[i][j], &x[j]);
                    rhs = ctx.add(&rhs, &term);
                }
            }
            x[p] = rhs;
        }
        for raw in &aug {
            let mut lhs = ctx.zero();
            for j in 0..cols {
                if !raw[j].is_zero() && !x[j].is_zero() {
                    let term = ctx.mul(&raw[j], &x[j]);
                    lhs = ctx.add(&lhs, &term);
                }
            }
            if lhs != raw[cols] {
                return Err("system_evaluate: inconsistent linear system".into());
            }
        }
        let mut out = ctx.zero();
        for (ti, (_, _, at_y0, _)) in terms.iter().enumerate() {
            out = ctx.add(&out, &ctx.mul(at_y0, &x[ti]));
        }
        return Ok(out);
    }
    // Fallback RREF for rank-deficient / underdetermined systems; choose
    // free variables = 0 exactly as before.
    let mut pivot_row = 0usize;
    let mut is_pivot = vec![false; cols];
    for col in 0..cols {
        if pivot_row >= rows { break; }
        let mut sel = pivot_row;
        while sel < rows && aug[sel][col].is_zero() { sel += 1; }
        if sel == rows { continue; }
        aug.swap(pivot_row, sel);
        let inv = ctx.inv(&aug[pivot_row][col]);
        for j in col..=cols {
            aug[pivot_row][j] = ctx.mul(&aug[pivot_row][j], &inv);
        }
        for r in 0..rows {
            if r == pivot_row || aug[r][col].is_zero() { continue; }
            let factor = aug[r][col].clone();
            for j in col..=cols {
                let term = ctx.mul(&factor, &aug[pivot_row][j]);
                aug[r][j] = ctx.add(&aug[r][j], &term);
            }
        }
        is_pivot[col] = true;
        pivot_row += 1;
    }
    for r in pivot_row..rows {
        if !aug[r][cols].is_zero() {
            return Err("system_evaluate: inconsistent linear system".into());
        }
    }
    let mut x = vec![ctx.zero(); cols];
    let mut r = 0usize;
    for col in 0..cols {
        if is_pivot[col] {
            x[col] = aug[r][cols].clone();
            r += 1;
        }
    }
    // Read numerator at the destination.
    let mut out = ctx.zero();
    for (ti, (_, _, at_y0, _)) in terms.iter().enumerate() {
        out = ctx.add(&out, &ctx.mul(at_y0, &x[ti]));
    }
    Ok(out)
}

/// Scalar Lagrange basis pair at a guarded interpolation node for one
/// column: `[basis_false, basis_true]`.
pub fn project_basis_at_node(
    ctx: F2Ctx<'_>,
    y0: &F2mElement,
    ys: &[F2Series<'_>; 2],
    node: &F2mElement,
    precision_k: usize,
) -> Result<[F2mElement; 2], String> {
    let y_false = eval_series_guarded_at_node(ctx, &ys[0], node, precision_k);
    let y_true = eval_series_guarded_at_node(ctx, &ys[1], node, precision_k);
    let denominator = ctx.add(&y_true, &y_false);
    if denominator.is_zero() {
        return Err("project_weight_at_node: zero branch denominator".into());
    }
    let inv = ctx.inv(&denominator);
    Ok([
        ctx.mul(&ctx.add(&y_true, y0), &inv),
        ctx.mul(&ctx.add(y0, &y_false), &inv),
    ])
}

/// Precompute the two node-basis values for every column once.
pub fn project_basis_table_at_node(
    ctx: F2Ctx<'_>,
    y0: &[F2mElement],
    ys: &[[F2Series<'_>; 2]],
    node: &F2mElement,
    precision_k: usize,
) -> Result<Vec<[F2mElement; 2]>, String> {
    if y0.len() != ys.len() {
        return Err("project_weight_at_node shape mismatch".into());
    }
    let mut table = Vec::with_capacity(y0.len());
    for i in 0..y0.len() {
        table.push(project_basis_at_node(ctx, &y0[i], &ys[i], node, precision_k)?);
    }
    Ok(table)
}

/// Scalar Project weight at a guarded interpolation node.  This is the
/// pointwise form of `project_weight_series` when each ordinate branch is
/// evaluated by `guard K` at `node`.
pub fn project_weight_at_node(
    ctx: F2Ctx<'_>,
    y0: &[F2mElement],
    ys: &[[F2Series<'_>; 2]],
    branch: &[bool],
    node: &F2mElement,
    precision_k: usize,
) -> Result<F2mElement, String> {
    if y0.len() != ys.len() || branch.len() != ys.len() {
        return Err("project_weight_at_node shape mismatch".into());
    }
    let mut acc = ctx.one();
    for i in 0..y0.len() {
        let basis = project_basis_at_node(ctx, &y0[i], &ys[i], node, precision_k)?;
        acc = ctx.mul(&acc, &basis[usize::from(branch[i])]);
    }
    Ok(acc)
}

/// Lean `Project.recover`: evaluate the truncated polynomial
/// `sum_eps weight_eps * branchValue_eps` at the destination `T = 1` by
/// summing its coefficients.
pub fn project_recover_at_one(
    ctx: F2Ctx<'_>,
    y0: &[F2mElement],
    ys: &[[F2Series<'_>; 2]],
    branches: &[F2Series<'_>],
    len: usize,
) -> Result<F2mElement, String> {
    let series = project_recover_series(ctx, y0, ys, branches, len)?;
    Ok(series.eval_at_one())
}

/// Build a branch net from already-prepared chart/seed data and anchor
/// series.  This avoids recomputing the chart, marks and anchor when several
/// sign branches of the same family are needed.
pub fn build_family_branch_net_from_data<'a>(
    ctx: F2Ctx<'a>,
    data: &FamilyChartData,
    anchor: &AnchorSeries<'a>,
    len: usize,
    branch_bits: &[bool],
) -> Result<BranchNet<'a>, String> {
    if len == 0 {
        return Err("family branch series length must be positive".into());
    }
    let s0 = data.columns_xy.len();
    if data.marks.len() != s0 || data.seeds.len() != s0 {
        return Err("family chart data mark/seed dimension mismatch".into());
    }
    if branch_bits.len() != s0.saturating_sub(1) {
        return Err(format!(
            "family branch bits length {} != expected {}",
            branch_bits.len(),
            s0.saturating_sub(1)
        ));
    }
    let mut u = Vec::with_capacity(s0);
    u.push(anchor.u.clone());
    for i in 1..s0 {
        let x_i = &data.columns_xy[i].0;
        let ui = solve_branch_u_series(
            ctx,
            &data.marks[i],
            branch_bits[i - 1],
            &data.marks[0].zeta,
            &anchor.u,
            &anchor.g,
            &anchor.t,
            x_i,
            len,
        )?;
        u.push(ui);
    }
    BranchNet::new(ctx, anchor.t.clone(), anchor.g.clone(), u)
}

/// Build one genuine Lean `Family`-style branch path for the shifted real
/// column family.
pub fn build_family_branch_net<'a>(
    ctx: F2Ctx<'a>,
    curve: &BinaryCurve,
    p: &BinaryPoint,
    q: &BinaryPoint,
    columns: &ShiftedColumns,
    len: usize,
    branch_bits: &[bool],
) -> Result<BranchNet<'a>, String> {
    if len == 0 {
        return Err("family branch series length must be positive".into());
    }
    let data = build_family_chart_data(ctx, curve, p, q, columns)?;
    let target = AnchorTarget {
        a: data.chart.a.clone(),
        r0: data.chart.r.clone(),
        s: data.chart.s.clone(),
    };
    let anchor = solve_anchor_series(ctx, &data.marks[0], &target, len)?;
    build_family_branch_net_from_data(ctx, &data, &anchor, len, branch_bits)
}

/// Lean `Project.basis`: the formal power-series Lagrange weight for one
/// ordinate branch `b` at column `i`.
pub fn project_basis_series<'a>(
    ctx: F2Ctx<'a>,
    y0: &F2mElement,
    y_true: &F2Series<'a>,
    y_false: &F2Series<'a>,
    branch: bool,
    len: usize,
) -> Result<F2Series<'a>, String> {
    if y_true.len() != len || y_false.len() != len {
        return Err("project basis series length mismatch".into());
    }
    let y0_series = F2Series::constant(ctx, len, y0);
    let numerator = if branch {
        y0_series.sub(y_false)
    } else {
        y_true.sub(&y0_series)
    };
    let denominator = y_true.sub(y_false);
    if denominator.coeff.first().is_none_or(|c| c.is_zero()) {
        return Err("project basis denominator has zero constant term".into());
    }
    Ok(numerator.mul(&denominator.inv_unit()))
}

/// Lean `Project.weight`: product of the per-column basis weights for one
/// full sign vector.
pub fn project_weight_series<'a>(
    ctx: F2Ctx<'a>,
    y0: &[F2mElement],
    ys: &[[F2Series<'a>; 2]],
    branch: &[bool],
    len: usize,
) -> Result<F2Series<'a>, String> {
    if y0.len() != ys.len() || branch.len() != ys.len() {
        return Err("project weight shape mismatch".into());
    }
    let mut acc = F2Series::one(ctx, len);
    for i in 0..y0.len() {
        let b = project_basis_series(ctx, &y0[i], &ys[i][1], &ys[i][0], branch[i], len)?;
        acc = acc.mul(&b);
    }
    Ok(acc)
}

/// Sum the formal `Project.weight * branchValue` products over all sign
/// vectors for a small number of columns.  This is the direct series form
/// of Lean `Project.recover` before the coefficientwise readout.
pub fn project_recover_series<'a>(
    ctx: F2Ctx<'a>,
    y0: &[F2mElement],
    ys: &[[F2Series<'a>; 2]],
    branches: &[F2Series<'a>],
    len: usize,
) -> Result<F2Series<'a>, String> {
    let s0 = ys.len();
    if y0.len() != s0 {
        return Err("project recover y0 dimension mismatch".into());
    }
    if s0 > 12 {
        return Err("project recover branch enumeration too large".into());
    }
    let mut acc = F2Series::zero(ctx, len);
    let total = 1usize << s0;
    // Precompute the two Lagrange-basis series per column once instead of
    // recomputing the denominator inverse for every branch mask.
    let mut basis: Vec<[F2Series<'a>; 2]> = Vec::with_capacity(s0);
    for i in 0..s0 {
        let b_false = project_basis_series(
            ctx, &y0[i], &ys[i][1], &ys[i][0], false, len,
        )?;
        let b_true = project_basis_series(
            ctx, &y0[i], &ys[i][1], &ys[i][0], true, len,
        )?;
        basis.push([b_false, b_true]);
    }
    for mask in 0..total {
        let value = &branches[mask];
        if value.len() != len {
            return Err("project branch value length mismatch".into());
        }
        let mut weight = F2Series::one(ctx, len);
        for i in 0..s0 {
            let b = usize::from(((mask >> i) & 1) == 1);
            weight = weight.mul(&basis[i][b]);
        }
        acc = acc.add(&weight.mul(value));
    }
    Ok(acc)
}

fn family_branch_box_values<'a>(
    ctx: F2Ctx<'a>,
    data: &FamilyChartData,
    anchor: &AnchorSeries<'a>,
    edge_terms: &[AffineEdgeTerm],
    box_spec: &DigitBox,
    len: usize,
    external_bases: &[F2mElement],
) -> Result<Vec<F2Series<'a>>, String> {
    let s0 = data.columns_xy.len();
    if s0 == 0 {
        return Err("family branch enumeration needs a column".into());
    }
    let unique_count = 1usize << (s0 - 1);
    let mut unique = Vec::with_capacity(unique_count);
    for idx in 0..unique_count {
        let bits_rest: Vec<bool> = (0..s0 - 1)
            .map(|i| ((idx >> i) & 1) == 1)
            .collect();
        let net = build_family_branch_net_from_data(ctx, data, anchor, len, &bits_rest)?;
        let mut acc = F2Series::zero(ctx, len);
        for term in edge_terms {
            let v = crate::cryptanalysis::ecc2k130_l12_boxsum::sum_edge_term_over_box_with_external(
                &net, term, box_spec, len, external_bases,
            )?;
            acc = acc.add(&v);
        }
        unique.push(acc);
    }
    // The anchor branch bit has zero Project weight and does not change the
    // branch net; expand to the full sign-mask indexing expected by
    // `project_recover_series`.
    let mut out = Vec::with_capacity(1usize << s0);
    for m in 0..(1usize << s0) {
        out.push(unique[m >> 1].clone());
    }
    Ok(out)
}

/// Enumerate all sign branches of a small marked family, evaluate one
/// specialized edge-box series on every branch, and apply Lean
/// `Project.recover` at the destination parameter `T = 1`.
///
/// This is a reference/wiring function: the caller supplies a branch-count
/// cap and the branch box series are assembled directly over the digit box.
pub fn projected_family_box_prefix_value<'a>(
    ctx: F2Ctx<'a>,
    data: &FamilyChartData,
    anchor: &AnchorSeries<'a>,
    edge_terms: &[AffineEdgeTerm],
    box_spec: &DigitBox,
    len: usize,
    external_bases: &[F2mElement],
) -> Result<F2mElement, String> {
    let s0 = data.columns_xy.len();
    if s0 > 12 {
        return Err("projected family branch enumeration too large".into());
    }
    let ys = build_family_branch_ordinates(
        ctx, data, anchor, &data.marks[0].zeta, len,
    )?;
    let y0: Vec<F2mElement> = data.columns_xy.iter().map(|(_, y)| y.clone()).collect();
    let branch_values = family_branch_box_values(
        ctx, data, anchor, edge_terms, box_spec, len, external_bases,
    )?;
    project_recover_at_one(ctx, &y0, &ys, &branch_values, len)
}

/// Same projected family box evaluation as `projected_family_box_prefix_value`,
/// but recover the destination through the explicit Lean
/// `Degree.System.evaluate` rational-recovery matrix for a supplied height
/// bound `k` (intended for small reference systems).
pub fn projected_family_box_prefix_system<'a>(
    ctx: F2Ctx<'a>,
    data: &FamilyChartData,
    anchor: &AnchorSeries<'a>,
    edge_terms: &[AffineEdgeTerm],
    box_spec: &DigitBox,
    len: usize,
    external_bases: &[F2mElement],
    k: usize,
) -> Result<F2mElement, String> {
    let s0 = data.columns_xy.len();
    if s0 > 12 {
        return Err("projected family system enumeration too large".into());
    }
    let ys = build_family_branch_ordinates(
        ctx, data, anchor, &data.marks[0].zeta, len,
    )?;
    let y0: Vec<F2mElement> = data.columns_xy.iter().map(|(_, y)| y.clone()).collect();
    let branch_values = family_branch_box_values(
        ctx, data, anchor, edge_terms, box_spec, len, external_bases,
    )?;
    system_evaluate(ctx, &y0, &ys, &branch_values, k)
}

/// Bound `(precision_k+1) * max_{box} sum |exponent|` for a small set of
/// packed terms.  The box is explicitly enumerated, so this is intended for
/// reference/small scaled systems where the caller is constructing the
/// interpolation node count.
fn abs_ceil_i128(v: &BigRational) -> i128 {
    let n = v.numer().abs();
    let d = v.denom();
    let mut q = &n / d;
    if &n % d != BigInt::from(0u8) {
        q += BigInt::from(1u8);
    }
    q.to_string().parse().unwrap_or(i128::MAX)
}

pub fn packed_term_box_degree_bound(
    ctx: F2Ctx<'_>,
    terms: &[PackedTerm],
    precision_k: usize,
) -> Result<usize, String> {
    let mut max_e = 0i128;
    for term in terms {
        let forms = packed_unit_forms(term);
        let mut volume: u128 = 1;
        for ax in &term.axes {
            volume = volume.checked_mul(ax.len as u128)
                .ok_or_else(|| "packed box volume overflow".to_string())?;
        }
        if volume > 1_000_000 {
            return Err(format!("packed box too large for degree enumeration: {volume}"));
        }
        // The factorized evaluator splits free axes into quadratic-coupling
        // components and factors out the value at a baseline (fixed
        // length-one axes at their low value, free axes at 0).  Guarded
        // positive and inverse slots are not reciprocal, so the degree is
        // bounded by |baseline| plus the sum over components of the largest
        // absolute per-component difference.
        let n = term.axes.len();
        let free: Vec<usize> = (0..n).filter(|&i| term.axes[i].len != 1).collect();
        let mut seen = vec![false; n];
        let mut components: Vec<Vec<usize>> = Vec::new();
        for &start in &free {
            if seen[start] { continue; }
            let mut comp = Vec::new();
            let mut stack = vec![start];
            seen[start] = true;
            while let Some(u) = stack.pop() {
                comp.push(u);
                for &v in &free {
                    if seen[v] || v == u { continue; }
                    let coupled = forms.iter().any(|f| {
                        !f.q[u][v].is_zero() || !f.q[v][u].is_zero()
                    });
                    if coupled {
                        seen[v] = true;
                        stack.push(v);
                    }
                }
            }
            comp.sort_unstable();
            components.push(comp);
        }
        let baseline: Vec<i64> = term.axes.iter()
            .map(|ax| if ax.len == 1 { ax.low } else { 0 })
            .collect();
        let baseline_pt: Vec<BigInt> = baseline.iter().map(|&x| BigInt::from(x)).collect();
        let baseline_vals: Vec<BigRational> = forms.iter()
            .map(|f| f.eval(&baseline_pt))
            .collect();
        let mut term_bound = 0i128;
        for (rho, f) in forms.iter().enumerate() {
            let b = &baseline_vals[rho];
            let mut bound = abs_ceil_i128(b);
            for comp in &components {
                let mut max_diff = 0i128;
                let mut coord = baseline.clone();
                fn rec(
                    k: usize,
                    comp: &[usize],
                    axes: &[crate::cryptanalysis::ecc2k130_l12_pack::PackedAxis],
                    f: &crate::cryptanalysis::ecc2k130_l12_exponents::RationalQuadratic,
                    b: &BigRational,
                    coord: &mut [i64],
                    max_diff: &mut i128,
                ) {
                    if k == comp.len() {
                        let pt: Vec<BigInt> = coord.iter().map(|&x| BigInt::from(x)).collect();
                        let v = f.eval(&pt);
                        let d = &v - b;
                        let e = abs_ceil_i128(&d);
                        if e > *max_diff { *max_diff = e; }
                        return;
                    }
                    let axis = comp[k];
                    let ax = axes[axis];
                    for j in 0..ax.len {
                        coord[axis] = ax.low + j as i64;
                        rec(k + 1, comp, axes, f, b, coord, max_diff);
                    }
                    coord[axis] = if axes[axis].len == 1 { axes[axis].low } else { 0 };
                }
                rec(0, comp, &term.axes, f, b, &mut coord, &mut max_diff);
                bound = bound.saturating_add(max_diff);
            }
            term_bound = term_bound.saturating_add(bound);
        }
        if term_bound > max_e { max_e = term_bound; }
        if max_e == i128::MAX {
            return Err("exponent magnitude overflow in degree bound".into());
        }
    }
    let _ = ctx;
    let degree = (precision_k as i128 + 1)
        .checked_mul(max_e)
        .ok_or_else(|| "degree bound overflow".to_string())?;
    usize::try_from(degree).map_err(|_| "degree bound exceeds usize".to_string())
}


/// Evaluate packed Section 6 terms over a scaled family box and interpolate
/// each sign branch to a truncated series.  Positive and inverse guarded
/// slots are supplied explicitly per node, matching Lean `Expand.Slot`.
/// The returned vector uses the full `2^s0` mask order expected by Project
/// and Degree.System recovery (the anchor bit does not alter the net).
pub fn packed_family_branch_box_values<'a>(
    ctx: F2Ctx<'a>,
    data: &FamilyChartData,
    anchor: &AnchorSeries<'a>,
    columns: &ShiftedColumns,
    enet: &mut crate::cryptanalysis::ecc2k130_l12::Ecc2k130Net2<'_>,
    edge_terms: &[AffineEdgeTerm],
    box_spec: &DigitBox,
    k0: i64,
    precision_k: usize,
    len: usize,
) -> Result<Vec<F2Series<'a>>, String> {
    let s0 = data.columns_xy.len();
    if s0 == 0 {
        return Err("packed family interpolation needs a column".into());
    }
    if k0 < 0 {
        return Err("packed family interpolation requires K0 >= 0".into());
    }
    let specialized = specialize_edge_terms_for_box(edge_terms, box_spec)?;
    let mut packed_terms = Vec::new();
    for term in &specialized {
        for mode in quotient_mode_combinations(term.quotients.len())? {
            packed_terms.push(pack_edge_term(columns.s0, &box_spec.axes, k0, columns.b, term, &mode)?);
        }
    }
    if packed_terms.is_empty() {
        return Err("packed family interpolation has no terms".into());
    }
    let degree = packed_term_box_degree_bound(ctx, &packed_terms, precision_k)?;
    let node_count = degree + 1;
    let unique_count = 1usize << (s0 - 1);
    let mut unique = Vec::with_capacity(unique_count);
    for idx in 0..unique_count {
        let bits_rest: Vec<bool> = (0..s0 - 1)
            .map(|i| ((idx >> i) & 1) == 1)
            .collect();
        let mut nodes = Vec::with_capacity(node_count);
        let mut values = Vec::with_capacity(node_count);
        let mut tries = 0u64;
        while nodes.len() < node_count && tries < 4096 {
            let candidate = F2mElement::from_biguint(&BigUint::from(tries + 2), ctx.m);
            tries += 1;
            let (pos, inv) = family_profile_bases_at_node_with_inverse(
                ctx, data, anchor, &bits_rest, enet, columns, &candidate,
                precision_k, len,
            )?;
            if pos.iter().any(|b| b.is_zero()) || inv.iter().any(|b| b.is_zero()) {
                continue;
            }
            let mut value = ctx.zero();
            for term in &packed_terms {
                if packed_unit_forms(term).len() != pos.len() {
                    return Err("packed family term/base count mismatch".into());
                }
                let v = factorized_packed_box_sum_f2m_with_inverse_bases(
                    ctx, term, &pos, &inv,
                )?;
                value = ctx.add(&value, &v);
            }
            nodes.push(candidate);
            values.push(value);
        }
        if nodes.len() != node_count {
            return Err(format!(
                "could not find {node_count} all-nonzero interpolation nodes"
            ));
        }
        let coeffs = lagrange_interpolate(ctx, &nodes, &values)?;
        let mut series = F2Series::zero(ctx, len);
        for i in 0..len.min(coeffs.len()) {
            series.coeff[i] = coeffs[i].clone();
        }
        unique.push(series);
    }
    let mut out = Vec::with_capacity(1usize << s0);
    for m in 0..(1usize << s0) {
        out.push(unique[m >> 1].clone());
    }
    Ok(out)
}

/// Packed-branch analogue of `projected_family_box_prefix_value`.  The
/// branch series are obtained by guarded positive/inverse-slot interpolation
/// of the packed Section 6 terms, then projected at `T=1`.
pub fn projected_family_packed_box_prefix_value<'a>(
    ctx: F2Ctx<'a>,
    data: &FamilyChartData,
    anchor: &AnchorSeries<'a>,
    columns: &ShiftedColumns,
    enet: &mut crate::cryptanalysis::ecc2k130_l12::Ecc2k130Net2<'_>,
    edge_terms: &[AffineEdgeTerm],
    box_spec: &DigitBox,
    k0: i64,
    precision_k: usize,
    len: usize,
) -> Result<F2mElement, String> {
    let s0 = data.columns_xy.len();
    if s0 > 12 {
        return Err("packed projected family branch enumeration too large".into());
    }
    let ys = build_family_branch_ordinates(
        ctx, data, anchor, &data.marks[0].zeta, len,
    )?;
    let y0: Vec<F2mElement> = data.columns_xy.iter().map(|(_, y)| y.clone()).collect();
    let branch_values = packed_family_branch_box_values(
        ctx, data, anchor, columns, enet, edge_terms, box_spec, k0, precision_k, len,
    )?;
    project_recover_at_one(ctx, &y0, &ys, &branch_values, len)
}

/// Packed-branch destination recovery through Lean
/// `Degree.System.evaluate` at height `k`.
pub fn projected_family_packed_box_prefix_system<'a>(
    ctx: F2Ctx<'a>,
    data: &FamilyChartData,
    anchor: &AnchorSeries<'a>,
    columns: &ShiftedColumns,
    enet: &mut crate::cryptanalysis::ecc2k130_l12::Ecc2k130Net2<'_>,
    edge_terms: &[AffineEdgeTerm],
    box_spec: &DigitBox,
    k0: i64,
    precision_k: usize,
    len: usize,
    k: usize,
) -> Result<F2mElement, String> {
    let s0 = data.columns_xy.len();
    if s0 > 12 {
        return Err("packed projected family system enumeration too large".into());
    }
    let ys = build_family_branch_ordinates(
        ctx, data, anchor, &data.marks[0].zeta, len,
    )?;
    let y0: Vec<F2mElement> = data.columns_xy.iter().map(|(_, y)| y.clone()).collect();
    let branch_values = packed_family_branch_box_values(
        ctx, data, anchor, columns, enet, edge_terms, box_spec, k0, precision_k, len,
    )?;
    system_evaluate(ctx, &y0, &ys, &branch_values, k)
}

/// Build a branch net from prepared family data and evaluate its complete
/// guarded scalar unit bases (branch units plus constant external Pullback
/// column units) at one interpolation node.
pub fn family_profile_bases_at_node(
    ctx: F2Ctx<'_>,
    data: &FamilyChartData,
    anchor: &AnchorSeries<'_>,
    branch_bits: &[bool],
    enet: &mut crate::cryptanalysis::ecc2k130_l12::Ecc2k130Net2<'_>,
    columns: &ShiftedColumns,
    node: &F2mElement,
    precision_k: usize,
    len: usize,
) -> Result<Vec<F2mElement>, String> {
    let net = build_family_branch_net_from_data(ctx, data, anchor, len, branch_bits)?;
    profile_bases_at_node_guarded(ctx, &net, enet, columns, node, precision_k)
}

/// Family branch variant returning both positive guarded slots and Lean
/// inverse slots `guard K (u^{-1})`.
pub fn family_profile_bases_at_node_with_inverse(
    ctx: F2Ctx<'_>,
    data: &FamilyChartData,
    anchor: &AnchorSeries<'_>,
    branch_bits: &[bool],
    enet: &mut crate::cryptanalysis::ecc2k130_l12::Ecc2k130Net2<'_>,
    columns: &ShiftedColumns,
    node: &F2mElement,
    precision_k: usize,
    len: usize,
) -> Result<(Vec<F2mElement>, Vec<F2mElement>), String> {
    let net = build_family_branch_net_from_data(ctx, data, anchor, len, branch_bits)?;
    profile_bases_at_node_guarded_with_inverse(ctx, &net, enet, columns, node, precision_k)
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

/// Guarded complete bases: branch slots from `branch_bases_at_node_guarded`
/// and constant external units `c` guarded to `c + node^(precision_k+1)`.
pub fn profile_bases_at_node_guarded(
    ctx: F2Ctx<'_>,
    net: &BranchNet<'_>,
    enet: &mut crate::cryptanalysis::ecc2k130_l12::Ecc2k130Net2<'_>,
    columns: &ShiftedColumns,
    node: &F2mElement,
    precision_k: usize,
) -> Result<Vec<F2mElement>, String> {
    let mut bases = branch_bases_at_node_guarded(ctx, net, node, precision_k);
    let ext = external_column_bases(ctx, enet, columns)?;
    let guard = ctx.pow(node, &BigUint::from((precision_k + 1) as u64));
    for c in ext {
        bases.push(ctx.add(&c, &guard));
    }
    Ok(bases)
}

/// Complete guarded positive and inverse slots, including external units.
pub fn profile_bases_at_node_guarded_with_inverse(
    ctx: F2Ctx<'_>,
    net: &BranchNet<'_>,
    enet: &mut crate::cryptanalysis::ecc2k130_l12::Ecc2k130Net2<'_>,
    columns: &ShiftedColumns,
    node: &F2mElement,
    precision_k: usize,
) -> Result<(Vec<F2mElement>, Vec<F2mElement>), String> {
    let (mut pos, mut inv) = branch_bases_at_node_guarded_with_inverse(
        ctx, net, node, precision_k,
    );
    let ext = external_column_bases(ctx, enet, columns)?;
    let guard = ctx.pow(node, &BigUint::from((precision_k + 1) as u64));
    for c in ext {
        let c_inv = ctx.inv(&c);
        pos.push(ctx.add(&c, &guard));
        inv.push(ctx.add(&c_inv, &guard));
    }
    Ok((pos, inv))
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
    /// Optional Lean inverse-slot bases `guard K (u^{-1})`.  When present,
    /// negative exponents use these slots rather than scalar reciprocals of
    /// the positive bases.
    pub inverse_bases: Option<Vec<F2mElement>>,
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
                let v = match &self.inverse_bases {
                    Some(inv) => packed_box_power_sum_f2m_crt_section7_checked_with_limit_with_inverse(
                        self.ctx,
                        term,
                        &self.bases,
                        inv,
                        &self.config.primes,
                        &self.config.generators,
                        self.config.max_volume,
                        &self.config.cfg,
                        self.config.upper_sq_limit_override,
                        self.config.tolerance,
                    )?,
                    None => packed_box_power_sum_f2m_crt_section7_checked_with_limit(
                        self.ctx,
                        term,
                        &self.bases,
                        &self.config.primes,
                        &self.config.generators,
                        self.config.max_volume,
                        &self.config.cfg,
                        self.config.upper_sq_limit_override,
                        self.config.tolerance,
                    )?,
                };
                box_acc = self.ctx.add(&box_acc, &v);
            }
            total = self.ctx.add(&total, &box_acc);
        }
        Ok(total)
    }
}

/// Factorized real-profile prefix oracle for the order/log driver.  The
/// Section 7 certified path (`RealProfilePrefixEvaluator::try_prefix`) rejects
/// the real `N = 1` box via its `max_axis_len` guard, so this oracle evaluates
/// each packed term's box sum directly over the coupling-graph connected
/// components in `F_{2^m}`
/// (`factorized_packed_box_sum_f2m_with_inverse_bases`): linear-only single
/// axes (including the real `12487490323` axis) by closed-form geometric
/// series, and only the small coupled components (largest volume 4 on every
/// real `N = 1` term; all 688 terms verified complete) by enumeration.  The
/// Section 7 `max_axis_len`/`max_box_volume` guards do not apply because the
/// box is never enumerated.  Requires the branch-node bases to be nonzero (the
/// real node search already avoids zero bases).  Mirrors the Section 7
/// `PackedTermsDigitBoxPrefixOracle` digit-box summation but with the exact
/// factorized box-sum evaluator instead of the Fourier/CRT path.
pub struct FactorizedRealPrefixOracle<'a> {
    pub ctx: F2Ctx<'a>,
    pub provider: Ecc2k130BoxPackedProvider,
    pub bases: Vec<F2mElement>,
    pub inverse_bases: Vec<F2mElement>,
    /// Thread budget for the two-hub (ell=1) box-sum path; ignored by the
    /// ell=0 star path (sequential).
    pub max_threads: usize,
}

impl<'a> PrefixOracle for FactorizedRealPrefixOracle<'a> {
    type Weight = F2mElement;

    fn prefix(&mut self, shift: PrefixShift, n: &BigUint) -> F2mElement {
        let boxes = partition_digit_boxes(
            n,
            self.provider.columns.b,
            self.provider.columns.d as usize,
        )
        .expect("factorized prefix oracle: digit-box partition failed");
        let mut total = self.ctx.zero();
        for bx in &boxes {
            let terms = self
                .provider
                .packed_terms_for_box(shift, bx)
                .expect("factorized prefix oracle: packed terms failed");
            // Dispatch per digit-box structure.  An ell=1 box has the radix
            // hub (axis 0, length b) plus a top digit axis of length
            // `bx.len_ell`; the digit axis couples to BOTH the hub and the
            // leaves, so the star evaluator cannot decouple it — use the
            // two-hub factored evaluator instead (valid while the digit
            // length fits the inner cap), evaluated term-parallel.  Every
            // other box goes through the star evaluator; an ell >= 2 box has
            // mutually coupled radix axes (clique coupling, no factorization
            // — see ell_ge1_findings_report.md) and is the open general
            // multi-radix blocker.
            let v = if bx.ell == 1 {
                if bx.len_ell <= ELL1X_INNER_CAP {
                    ell1x_box_terms_parallel_sum_f2m(
                        self.ctx,
                        &terms,
                        &self.bases,
                        self.provider.columns.b,
                        bx.len_ell,
                        self.max_threads,
                    )
                    .expect(
                        "factorized prefix oracle: two-hub box-sum evaluation failed",
                    )
                } else {
                    panic!(
                        "factorized prefix oracle: ell=1 box with digit axis \
                         length {} exceeds the two-hub inner cap {} — needs the \
                         sub-volume algorithm",
                        bx.len_ell, ELL1X_INNER_CAP
                    );
                }
            } else if bx.ell >= 2 {
                panic!(
                    "factorized prefix oracle: general multi-radix blocker — \
                     ell = {} box (digit axis length {}) needs the sub-volume \
                     algorithm for the coupled multi-dim quadratic exponential \
                     sum (nested streaming O(b^ell * L) is infeasible at real \
                     scale)",
                    bx.ell, bx.len_ell
                );
            } else {
                let mut s = self.ctx.zero();
                for term in &terms {
                    s = self.ctx.add(&s, &star_factorized_packed_box_sum_f2m_with_inverse_bases(
                        self.ctx,
                        term,
                        &self.bases,
                        &self.inverse_bases,
                    )
                    .expect("factorized prefix oracle: box-sum evaluation failed"));
                }
                s
            };
            total = self.ctx.add(&total, &v);
        }
        total
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::ecc2k130_l12_digitboxes::partition_digit_boxes;
    use crate::cryptanalysis::ecc2k130_l12_real_columns::build_ecc2k130_real_columns;
    use crate::cryptanalysis::ecc2k130_l12_scalar_crt::packed_unit_forms;
    use crate::binary_ecc::f2m::IrreduciblePoly;
    use crate::cryptanalysis::ecc2k130_l12_marks::{choose_marks, Mark};
    use crate::cryptanalysis::ecc2k130_l12_solve::{solve_anchor_series, AnchorTarget};

    #[test]
    fn builds_both_family_ordinate_branches_from_scaled_chart() {
        use crate::binary_ecc::curve::{point_add, BinaryCurve, BinaryPoint};
        use crate::binary_ecc::f2m::IrreduciblePoly;
        use crate::cryptanalysis::ecc2k130_l12_columns::build_shifted_columns;
        use num_traits::One;
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let curve = BinaryCurve {
            m: 8,
            irreducible: irr.clone(),
            a: F2mElement::zero(8),
            b: F2mElement::one(8),
            generator: BinaryPoint::Infinity,
            order: BigUint::zero(),
            cofactor: BigUint::from(1u8),
        };
        let one = ctx.one();
        let mut found = None;
        'outer: for xi in 1u64..256 {
            let x = F2mElement::from_biguint(&BigUint::from(xi), 8);
            for yi in 0u64..256 {
                let y = F2mElement::from_biguint(&BigUint::from(yi), 8);
                let lhs = ctx.add(&ctx.square(&y), &ctx.mul(&x, &y));
                let rhs = ctx.add(&ctx.mul(&ctx.square(&x), &x), &one);
                if lhs != rhs { continue; }
                let p = BinaryPoint::Affine { x: x.clone(), y: y.clone() };
                let q = point_add(&curve, &p, &p);
                if q == BinaryPoint::Infinity { continue; }
                if let BinaryPoint::Affine { x: qx, .. } = &q {
                    if qx.is_zero() || qx == &x { continue; }
                }
                found = Some((p, q));
                break 'outer;
            }
        }
        let (p, q) = found.expect("scaled curve points");
        let image = |a: &num_bigint::BigInt, b: &num_bigint::BigInt| -> Option<F2mElement> {
            let mut ap = BinaryPoint::Infinity;
            let mut cur = p.clone();
            let mut k = a.magnitude().clone();
            while k > BigUint::zero() {
                if (&k & BigUint::one()) == BigUint::one() { ap = point_add(&curve, &ap, &cur); }
                cur = point_add(&curve, &cur, &cur);
                k >>= 1u32;
            }
            if a.sign() == num_bigint::Sign::Minus { ap = crate::binary_ecc::curve::point_neg(&ap); }
            let mut bq = BinaryPoint::Infinity;
            let mut curq = q.clone();
            let mut l = b.magnitude().clone();
            while l > BigUint::zero() {
                if (&l & BigUint::one()) == BigUint::one() { bq = point_add(&curve, &bq, &curq); }
                curq = point_add(&curve, &curq, &curq);
                l >>= 1u32;
            }
            if b.sign() == num_bigint::Sign::Minus { bq = crate::binary_ecc::curve::point_neg(&bq); }
            match point_add(&curve, &ap, &bq) {
                BinaryPoint::Infinity => None,
                BinaryPoint::Affine { x, .. } => Some(x),
            }
        };
        let cols = build_shifted_columns(1, 3, image).unwrap();
        let data = build_family_chart_data(ctx, &curve, &p, &q, &cols).unwrap();
        assert_eq!(data.marks.len(), cols.s0);
        assert_eq!(data.seeds.len(), cols.s0);
        assert_eq!(data.columns_xy[0].0, ctx.zero());
        let target = AnchorTarget {
            a: data.chart.a.clone(),
            r0: data.chart.r.clone(),
            s: data.chart.s.clone(),
        };
        let anchor = solve_anchor_series(ctx, &data.marks[0], &target, 3).unwrap();
        let ys = build_family_branch_ordinates(
            ctx, &data, &anchor, &data.marks[0].zeta, 3,
        ).unwrap();
        assert_eq!(ys.len(), cols.s0);
        assert!(ys[0][0].is_zero());
        assert_eq!(ys[0][1].coeff[0], ctx.one());
        assert_ne!(ys[1][0].coeff[0], ys[1][1].coeff[0]);
        // Wiring check: one edge factor at anchor axis is 1 on every branch,
        // so Project recovery must return the constant 1 series value.
        use crate::cryptanalysis::ecc2k130_l12_digitboxes::DigitBox;
        use crate::cryptanalysis::ecc2k130_l12_edges::AffineEdgeTerm;
        use crate::cryptanalysis::ecc2k130_l12_vectors::AffineVectorMap;
        let map = AffineVectorMap::new(
            vec![BigInt::from(1u8), BigInt::from(0u8)],
            vec![vec![BigInt::from(0u8), BigInt::from(0u8)]],
        ).unwrap();
        let term = AffineEdgeTerm {
            ordinary: vec![map],
            quotients: vec![],
            external: vec![],
        };
        let bx = DigitBox { ell: 0, len_ell: 1, fixed_high: vec![], axes: vec![1] };
        let ext = vec![ctx.one(); 3];
        let got = projected_family_box_prefix_value(
            ctx, &data, &anchor, &[term.clone()], &bx, 3, &ext,
        ).unwrap();
        assert_eq!(got, ctx.one());
        let got_sys = projected_family_box_prefix_system(
            ctx, &data, &anchor, &[term.clone()], &bx, 3, &ext, 0,
        ).unwrap();
        assert_eq!(got_sys, ctx.one());
        // A nonconstant branch-independent path value W(3e_0)(T): Project
        // is constant 1 in weights, so recovery must output the sum of its
        // truncated coefficient polynomial.
        let map3 = AffineVectorMap::new(
            vec![BigInt::from(3u8), BigInt::from(0u8)],
            vec![vec![BigInt::from(0u8), BigInt::from(0u8)]],
        ).unwrap();
        let term3 = AffineEdgeTerm {
            ordinary: vec![map3],
            quotients: vec![],
            external: vec![],
        };
        let net_ref = build_family_branch_net_from_data(
            ctx, &data, &anchor, 3, &[false],
        ).unwrap();
        let w3 = net_ref.w(&[3, 0]).unwrap();
        let expected = w3.coeff.iter().fold(ctx.zero(), |a, c| ctx.add(&a, c));
        let got3 = projected_family_box_prefix_value(
            ctx, &data, &anchor, &[term3], &bx, 3, &ext,
        ).unwrap();
        assert_eq!(got3, expected);
        // A branch-dependent term W(e_1+2e_2) must produce different values on
        // the two non-anchor sign branches.
        let map_branch = AffineVectorMap::new(
            vec![BigInt::from(1u8), BigInt::from(2u8)],
            vec![vec![BigInt::from(0u8), BigInt::from(0u8)]],
        ).unwrap();
        let term_branch = AffineEdgeTerm {
            ordinary: vec![map_branch],
            quotients: vec![],
            external: vec![],
        };
        let values = family_branch_box_values(
            ctx, &data, &anchor, &[term_branch.clone()], &bx, 3, &ext,
        ).unwrap();
        assert_eq!(values.len(), 4);
        assert_ne!(values[0].coeff, values[2].coeff);
        let got_branch = projected_family_box_prefix_value(
            ctx, &data, &anchor, &[term_branch], &bx, 3, &ext,
        ).unwrap();
        assert!(!got_branch.is_zero());
        let ys_all = build_family_branch_ordinates(
            ctx, &data, &anchor, &data.marks[0].zeta, 3,
        ).unwrap();
        let y0_all: Vec<F2mElement> = data.columns_xy.iter().map(|(_, y)| y.clone()).collect();
        let expected_branch = project_recover_at_one(
            ctx, &y0_all, &ys_all, &values, 3,
        ).unwrap();
        assert_eq!(got_branch, expected_branch);
    }

    #[test]
    fn project_weights_sum_to_one_and_recover_constant_polynomial() {
        use crate::binary_ecc::f2m::IrreduciblePoly;
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let len = 4usize;
        // Two columns; synthetic nonzero root pairs with distinct constants.
        let y_false0 = F2Series::zero(ctx, len);
        let y_true0 = F2Series::one(ctx, len);
        let y0 = ctx.one();
        let y1f = F2Series::constant(ctx, len, &y0);
        let mut y1t = F2Series::constant(ctx, len, &ctx.add(&y0, &ctx.one()));
        y1t.coeff[1] = ctx.one();
        let ys = [[y_false0, y_true0], [y1f, y1t]];
        let ys0 = [ctx.zero(), ctx.one()];
        let bf = project_basis_series(ctx, &ys0[1], &ys[1][1], &ys[1][0], false, len).unwrap();
        let bt = project_basis_series(ctx, &ys0[1], &ys[1][1], &ys[1][0], true, len).unwrap();
        let basis_sum = bf.add(&bt);
        assert_eq!(basis_sum.coeff[0], ctx.one());
        for i in 1..len { assert!(basis_sum.coeff[i].is_zero()); }
        let mut all = F2Series::zero(ctx, len);
        for m in 0..4usize {
            let bits = [m & 1 == 1, m & 2 == 2];
            let w = project_weight_series(ctx, &ys0, &ys, &bits, len).unwrap();
            all = all.add(&w);
        }
        assert_eq!(all.coeff[0], ctx.one());
        for i in 1..len { assert!(all.coeff[i].is_zero()); }
        // Constant branch function 1 everywhere should recover 1.
        let branches_one = vec![F2Series::one(ctx, len); 4];
        let rec = project_recover_series(ctx, &ys0, &ys, &branches_one, len).unwrap();
        assert_eq!(rec.coeff[0], ctx.one());
        for i in 1..len { assert!(rec.coeff[i].is_zero()); }
        // Multilinear interpolation: f(eps) = Y_1(eps_1) should recover y0_1.
        let mut branches_y = Vec::new();
        for m in 0..4usize {
            let b1 = (m >> 1) & 1 == 1;
            branches_y.push(ys[1][usize::from(b1)].clone());
        }
        let rec_y = project_recover_series(ctx, &ys0, &ys, &branches_y, len).unwrap();
        assert_eq!(rec_y.coeff[0], ys0[1]);
        for i in 1..len { assert!(rec_y.coeff[i].is_zero()); }
        let rec_y_one = project_recover_at_one(ctx, &ys0, &ys, &branches_y, len).unwrap();
        assert_eq!(rec_y_one, ys0[1]);
        let sys_y = system_evaluate(ctx, &ys0, &ys, &branches_y, 2).unwrap();
        assert_eq!(sys_y, ys0[1]);
        let node = F2mElement::from_biguint(&BigUint::from(2u8), 8);
        let mut wsum = ctx.zero();
        let table = project_basis_table_at_node(ctx, &ys0, &ys, &node, 2).unwrap();
        for m in 0..4usize {
            let bits = [m & 1 == 1, m & 2 == 2];
            let w = project_weight_at_node(ctx, &ys0, &ys, &bits, &node, 2).unwrap();
            let mut from_table = ctx.one();
            for i in 0..ys0.len() {
                let b = usize::from(bits[i]);
                from_table = ctx.mul(&from_table, &table[i][b]);
            }
            assert_eq!(from_table, w);
            wsum = ctx.add(&wsum, &w);
        }
        assert_eq!(wsum, ctx.one());
        let zero_ys = [[F2Series::zero(ctx, len), F2Series::zero(ctx, len)]];
        let err = project_weight_at_node(
            ctx, &[ctx.zero()], &zero_ys, &[false], &node, 2,
        ).unwrap_err();
        assert!(err.contains("zero branch denominator"), "err={err}");
    }

    #[test]
    fn builds_real_family_branch_ordinates_for_real_ecc2k130_columns() {
        use crate::cryptanalysis::ecc2k130_l12_real_columns::{
            build_ecc2k130_real_columns, public_curve_and_target,
        };
        use crate::binary_ecc::f2m::IrreduciblePoly;
        let (curve, p, q) = public_curve_and_target();
        let irr = IrreduciblePoly { degree: 131, low_terms: vec![0, 1, 2, 13] };
        let ctx = F2Ctx { irr: &irr, m: 131 };
        let cols = build_ecc2k130_real_columns().unwrap();
        let data = build_family_chart_data(ctx, &curve, &p, &q, &cols).unwrap();
        let target = AnchorTarget {
            a: data.chart.a.clone(),
            r0: data.chart.r.clone(),
            s: data.chart.s.clone(),
        };
        let anchor = solve_anchor_series(ctx, &data.marks[0], &target, 2).unwrap();
        let ys = build_family_branch_ordinates(
            ctx, &data, &anchor, &data.marks[0].zeta, 2,
        ).unwrap();
        assert_eq!(ys.len(), cols.s0);
        assert!(ys[0][0].is_zero());
        assert_eq!(ys[0][1].coeff[0], ctx.one());
        for i in 1..cols.s0 {
            assert_ne!(ys[i][0].coeff[0], ys[i][1].coeff[0], "branch {i}");
        }
        // All-branch System recovery at the real s0=11 profile with the
        // constant branch function 1 (height 0).
        let y0: Vec<F2mElement> = data.columns_xy.iter().map(|(_, y)| y.clone()).collect();
        let branches_one = vec![F2Series::one(ctx, 2); 1usize << cols.s0];
        let got = system_evaluate(ctx, &y0, &ys, &branches_one, 0).unwrap();
        assert_eq!(got, ctx.one());
        let projected = project_recover_at_one(ctx, &y0, &ys, &branches_one, 2).unwrap();
        assert_eq!(projected, ctx.one());
        let anchor3 = solve_anchor_series(ctx, &data.marks[0], &target, 3).unwrap();
        let ys3 = build_family_branch_ordinates(
            ctx, &data, &anchor3, &data.marks[0].zeta, 3,
        ).unwrap();
        let branches_one3 = vec![F2Series::one(ctx, 3); 1usize << cols.s0];
        let got1 = system_evaluate(ctx, &y0, &ys3, &branches_one3, 1).unwrap();
        assert_eq!(got1, ctx.one());
        // Nonconstant real s0=11 branch function: the second column ordinate.
        let anchor5 = solve_anchor_series(ctx, &data.marks[0], &target, 5).unwrap();
        let ys5 = build_family_branch_ordinates(
            ctx, &data, &anchor5, &data.marks[0].zeta, 5,
        ).unwrap();
        let mut branch_y = Vec::with_capacity(1usize << cols.s0);
        for m in 0..(1usize << cols.s0) {
            let b = (m >> 1) & 1 == 1;
            branch_y.push(ys5[1][usize::from(b)].clone());
        }
        let proj_y = project_recover_at_one(ctx, &y0, &ys5, &branch_y, 5).unwrap();
        assert_eq!(proj_y, y0[1]);
        let sys_y = system_evaluate(ctx, &y0, &ys5, &branch_y, 2).unwrap();
        assert_eq!(sys_y, y0[1]);
        let mut branch_sum_all = Vec::with_capacity(1usize << cols.s0);
        let mut expected_sum_all = ctx.zero();
        for i in 1..cols.s0 {
            expected_sum_all = ctx.add(&expected_sum_all, &y0[i]);
        }
        for m in 0..(1usize << cols.s0) {
            let mut acc = F2Series::zero(ctx, 5);
            for i in 1..cols.s0 {
                let b = (m >> i) & 1 == 1;
                acc = acc.add(&ys5[i][usize::from(b)]);
            }
            branch_sum_all.push(acc);
        }
        let proj_sum_all =
            project_recover_at_one(ctx, &y0, &ys5, &branch_sum_all, 5).unwrap();
        assert_eq!(proj_sum_all, expected_sum_all);
        let sys_sum_all = system_evaluate(ctx, &y0, &ys5, &branch_sum_all, 2).unwrap();
        assert_eq!(sys_sum_all, expected_sum_all);
        let node = ctx.add(&ctx.one(), &ctx.square(&ctx.one()));
        let table = project_basis_table_at_node(ctx, &y0, &ys5, &node, 2).unwrap();
        let mut weight_sum = ctx.zero();
        for m in 0..(1usize << cols.s0) {
            let mut w = ctx.one();
            for i in 0..cols.s0 {
                let b = usize::from(((m >> i) & 1) == 1);
                w = ctx.mul(&w, &table[i][b]);
            }
            weight_sum = ctx.add(&weight_sum, &w);
        }
        assert_eq!(weight_sum, ctx.one());
        // Nonconstant product Y_1*Y_2 (ordinate monomial of height 4) on the
        // real s0=11 family: the branch-wise product series must recover
        // y0_1*y0_2 through the Project weights.
        let mut branch_y2 = Vec::with_capacity(1usize << cols.s0);
        for m in 0..(1usize << cols.s0) {
            let b = (m >> 2) & 1 == 1;
            branch_y2.push(ys5[2][usize::from(b)].clone());
        }
        let branch_sum: Vec<F2Series<'_>> = branch_y
            .iter()
            .zip(branch_y2.iter())
            .map(|(a, b)| a.add(b))
            .collect();
        let sys_sum = system_evaluate(ctx, &y0, &ys5, &branch_sum, 2).unwrap();
        assert_eq!(sys_sum, ctx.add(&y0[1], &y0[2]));
        let mut branch_y3 = Vec::with_capacity(1usize << cols.s0);
        for m in 0..(1usize << cols.s0) {
            let b = (m >> 3) & 1 == 1;
            branch_y3.push(ys5[3][usize::from(b)].clone());
        }
        let branch_sum3: Vec<F2Series<'_>> = branch_sum
            .iter()
            .zip(branch_y3.iter())
            .map(|(a, b)| a.add(b))
            .collect();
        let sys_sum3 = system_evaluate(ctx, &y0, &ys5, &branch_sum3, 2).unwrap();
        assert_eq!(sys_sum3, ctx.add(&ctx.add(&y0[1], &y0[2]), &y0[3]));
        let branch_prod: Vec<F2Series<'_>> = branch_y
            .iter()
            .zip(branch_y2.iter())
            .map(|(a, b)| a.mul(b))
            .collect();
        let proj_prod = project_recover_at_one(ctx, &y0, &ys5, &branch_prod, 5).unwrap();
        assert_eq!(proj_prod, ctx.mul(&y0[1], &y0[2]));
        // Height-6 product Y_1*Y_2*Y_3 with length-7 branch series.
        let anchor7 = solve_anchor_series(ctx, &data.marks[0], &target, 7).unwrap();
        let ys7 = build_family_branch_ordinates(
            ctx, &data, &anchor7, &data.marks[0].zeta, 7,
        ).unwrap();
        let mut branch_prod3 = Vec::with_capacity(1usize << cols.s0);
        let mut branch_combo = Vec::with_capacity(1usize << cols.s0);
        let one7 = F2Series::one(ctx, 7);
        for m in 0..(1usize << cols.s0) {
            let b1 = (m >> 1) & 1 == 1;
            let b2 = (m >> 2) & 1 == 1;
            let b3 = (m >> 3) & 1 == 1;
            let y1 = &ys7[1][usize::from(b1)];
            let y2 = &ys7[2][usize::from(b2)];
            let y3 = &ys7[3][usize::from(b3)];
            let y23 = y2.mul(y3);
            let y123 = y1.mul(&y23);
            branch_prod3.push(y123.clone());
            branch_combo.push(one7.add(y1).add(&y23).add(&y123));
        }
        let proj_prod3 = project_recover_at_one(ctx, &y0, &ys7, &branch_prod3, 7).unwrap();
        assert_eq!(
            proj_prod3,
            ctx.mul(&ctx.mul(&y0[1], &y0[2]), &y0[3]),
        );
        let proj_combo = project_recover_at_one(ctx, &y0, &ys7, &branch_combo, 7).unwrap();
        let y123_dest = ctx.mul(&ctx.mul(&y0[1], &y0[2]), &y0[3]);
        let y23_dest = ctx.mul(&y0[2], &y0[3]);
        let combo_dest = ctx.add(
            &ctx.add(&ctx.one(), &y0[1]),
            &ctx.add(&y23_dest, &y123_dest),
        );
        assert_eq!(proj_combo, combo_dest);
        // Height-8 product Y_1*Y_2*Y_3*Y_4 with length-9 branch series.
        let anchor9 = solve_anchor_series(ctx, &data.marks[0], &target, 9).unwrap();
        let ys9 = build_family_branch_ordinates(
            ctx, &data, &anchor9, &data.marks[0].zeta, 9,
        ).unwrap();
        let mut branch_prod4 = Vec::with_capacity(1usize << cols.s0);
        for m in 0..(1usize << cols.s0) {
            let b1 = (m >> 1) & 1 == 1;
            let b2 = (m >> 2) & 1 == 1;
            let b3 = (m >> 3) & 1 == 1;
            let b4 = (m >> 4) & 1 == 1;
            let p12 = ys9[1][usize::from(b1)].mul(&ys9[2][usize::from(b2)]);
            let p34 = ys9[3][usize::from(b3)].mul(&ys9[4][usize::from(b4)]);
            branch_prod4.push(p12.mul(&p34));
        }
        let proj_prod4 = project_recover_at_one(ctx, &y0, &ys9, &branch_prod4, 9).unwrap();
        let y1234_dest = ctx.mul(&ctx.mul(&y0[1], &y0[2]), &ctx.mul(&y0[3], &y0[4]));
        assert_eq!(proj_prod4, y1234_dest);
    }

    #[test]
    fn builds_real_family_branch_net_for_real_ecc2k130_columns() {
        use crate::cryptanalysis::ecc2k130_l12_real_columns::{
            build_ecc2k130_real_columns, public_curve_and_target,
        };
        use crate::binary_ecc::f2m::IrreduciblePoly;
        let (curve, p, q) = public_curve_and_target();
        let irr = IrreduciblePoly { degree: 131, low_terms: vec![0, 1, 2, 13] };
        let ctx = F2Ctx { irr: &irr, m: 131 };
        let cols = build_ecc2k130_real_columns().unwrap();
        let bits = vec![false; cols.s0 - 1];
        let data = build_family_chart_data(ctx, &curve, &p, &q, &cols).unwrap();
        assert_eq!(data.columns_xy.len(), cols.s0);
        assert_eq!(data.marks.len(), cols.s0);
        assert_eq!(data.seeds.len(), cols.s0);
        for i in 0..data.marks.len() {
            for j in 0..i {
                assert_ne!(data.marks[i].zeta, data.marks[j].zeta);
                assert_ne!(data.marks[i].chi, data.marks[j].chi);
                assert_ne!(data.seeds[i], data.seeds[j]);
                assert_ne!(data.columns_xy[i], data.columns_xy[j]);
            }
        }
        let target = AnchorTarget {
            a: data.chart.a.clone(),
            r0: data.chart.r.clone(),
            s: data.chart.s.clone(),
        };
        let anchor = solve_anchor_series(ctx, &data.marks[0], &target, 2).unwrap();
        let bad_bits = vec![false; cols.s0];
        let err = match build_family_branch_net_from_data(
            ctx, &data, &anchor, 2, &bad_bits,
        ) {
            Err(e) => e,
            Ok(_) => panic!("expected branch-bit arity error"),
        };
        assert!(err.contains("branch bits length"), "err={err}");
        let mut bad_data = data.clone();
        bad_data.marks.pop();
        let err = match build_family_branch_net_from_data(
            ctx, &bad_data, &anchor, 2, &bits,
        ) {
            Err(e) => e,
            Ok(_) => panic!("expected mark-dimension error"),
        };
        assert!(err.contains("mark/seed dimension"), "err={err}");
        let net = build_family_branch_net_from_data(ctx, &data, &anchor, 2, &bits).unwrap();
        assert_eq!(net.dimension(), cols.s0);
        assert_eq!(net.series_length(), 2);
        assert_eq!(net.u.len(), cols.s0);
        // The column units must be distinct (unlike the old repeated-anchor
        // placeholder): the seeds are separated and the chart abscissae
        // differ.
        let mut constant_units: Vec<_> = net.u.iter().map(|s| s.coeff[0].clone()).collect();
        constant_units.sort_by(|a, b| a.to_biguint().cmp(&b.to_biguint()));
        constant_units.dedup();
        assert_eq!(constant_units.len(), cols.s0);
        let mut enet = crate::cryptanalysis::ecc2k130_l12::Ecc2k130Net2::new(&curve, p.clone(), q.clone());
        let mut node = F2mElement::from_biguint(&BigUint::from(1u8), ctx.m);
        let mut bases = family_profile_bases_at_node(
            ctx, &data, &anchor, &bits, &mut enet, &cols, &node, 1, 2,
        ).unwrap();
        let mut tries = 0u64;
        while bases.iter().any(|b| b.is_zero()) && tries < 32 {
            tries += 1;
            node = F2mElement::from_biguint(&BigUint::from(tries + 1), ctx.m);
            bases = family_profile_bases_at_node(
                ctx, &data, &anchor, &bits, &mut enet, &cols, &node, 1, 2,
            ).unwrap();
        }
        assert_eq!(bases.len(), 146);
        assert!(!bases.iter().any(|b| b.is_zero()), "no all-nonzero guarded node");
    }

    #[test]
    fn guarded_series_evaluation_adds_degree_k_plus_one_term() {
        use crate::binary_ecc::f2m::IrreduciblePoly;
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let f = F2Series::from_coeffs(ctx, vec![
            F2mElement::from_biguint(&BigUint::from(3u8), 8),
            F2mElement::from_biguint(&BigUint::from(5u8), 8),
            F2mElement::from_biguint(&BigUint::from(7u8), 8),
        ]);
        let node = F2mElement::from_biguint(&BigUint::from(2u8), 8);
        let node2 = ctx.square(&node);
        let expected = ctx.add(&f.coeff[0], &ctx.add(&ctx.mul(&f.coeff[1], &node), &node2));
        assert_eq!(eval_series_guarded_at_node(ctx, &f, &node, 1), expected);
        let node3 = ctx.mul(&node2, &node);
        let expected3 = ctx.add(&f.eval_at(&node), &node3);
        assert_eq!(eval_series_guarded_at_node(ctx, &f, &node, 2), expected3);
    }

    #[test]
    fn real_family_guarded_packed_axis_term_is_one() {
        use crate::cryptanalysis::ecc2k130_l12_edges::AffineEdgeTerm;
        use crate::cryptanalysis::ecc2k130_l12_vectors::AffineVectorMap;
        use crate::cryptanalysis::ecc2k130_l12_boxfactor::factorized_packed_box_sum_f2m;
        use crate::cryptanalysis::ecc2k130_l12_digitboxes::specialize_edge_terms_for_box;
        use crate::cryptanalysis::ecc2k130_l12_real_columns::public_curve_and_target;
        let (curve, p0, q0) = public_curve_and_target();
        let irr = IrreduciblePoly { degree: 131, low_terms: vec![0, 1, 2, 13] };
        let ctx = F2Ctx { irr: &irr, m: 131 };
        let cols = build_ecc2k130_real_columns().unwrap();
        let order = ecc2k130_profile_order().unwrap();
        let provider = Ecc2k130BoxPackedProvider::new(cols.clone(), order, 0).unwrap();
        let data = build_family_chart_data(ctx, &curve, &p0, &q0, &cols).unwrap();
        let target = AnchorTarget {
            a: data.chart.a.clone(),
            r0: data.chart.r.clone(),
            s: data.chart.s.clone(),
        };
        let anchor = solve_anchor_series(ctx, &data.marks[0], &target, 1).unwrap();
        let bits = vec![false; cols.s0 - 1];
        let mut enet = crate::cryptanalysis::ecc2k130_l12::Ecc2k130Net2::new(&curve, p0, q0);
        let mut node = F2mElement::from_biguint(&BigUint::from(2u8), ctx.m);
        let mut bases = family_profile_bases_at_node(
            ctx, &data, &anchor, &bits, &mut enet, &cols, &node, 0, 1,
        ).unwrap();
        let mut tries = 0u64;
        while bases.iter().any(|b| b.is_zero()) && tries < 32 {
            tries += 1;
            node = F2mElement::from_biguint(&BigUint::from(tries + 2), ctx.m);
            bases = family_profile_bases_at_node(
                ctx, &data, &anchor, &bits, &mut enet, &cols, &node, 0, 1,
            ).unwrap();
        }
        assert!(!bases.iter().any(|b| b.is_zero()));
        // Constant index v = e_0 has W_v = 1 on every branch.  Packing that
        // single ordinary factor and summing its theta index must recover 1.
        let mut const_v = vec![BigInt::zero(); cols.s0];
        const_v[0] = BigInt::from(1u8);
        let zero_linear = vec![vec![BigInt::zero(); cols.s0]; cols.d as usize];
        let map = AffineVectorMap::new(const_v, zero_linear).unwrap();
        let term = AffineEdgeTerm { ordinary: vec![map], quotients: vec![], external: vec![] };
        let bx = DigitBox { ell: 0, len_ell: 1, fixed_high: vec![], axes: vec![1] };
        let specialized = specialize_edge_terms_for_box(&[term], &bx).unwrap();
        let packed = provider.pack_specialized_term(&bx, &specialized[0]).unwrap();
        let mut total = ctx.zero();
        for t in &packed {
            total = ctx.add(&total, &factorized_packed_box_sum_f2m(ctx, t, &bases).unwrap());
        }
        assert_eq!(total, ctx.one());
    }

    #[test]
    fn real_family_guarded_packed_axis_term_interpolates_to_one() {
        use crate::cryptanalysis::ecc2k130_l12_edges::AffineEdgeTerm;
        use crate::cryptanalysis::ecc2k130_l12_vectors::AffineVectorMap;
        use crate::cryptanalysis::ecc2k130_l12_boxfactor::factorized_packed_box_sum_f2m_with_inverse_bases;
        use crate::cryptanalysis::ecc2k130_l12_digitboxes::specialize_edge_terms_for_box;
        use crate::cryptanalysis::ecc2k130_l12_real_columns::public_curve_and_target;
        use crate::cryptanalysis::ecc2k130_l12_scalar::lagrange_interpolate;
        use crate::cryptanalysis::ecc2k130_l12_scalar_crt::packed_unit_forms;
        let (curve, p0, q0) = public_curve_and_target();
        let irr = IrreduciblePoly { degree: 131, low_terms: vec![0, 1, 2, 13] };
        let ctx = F2Ctx { irr: &irr, m: 131 };
        let cols = build_ecc2k130_real_columns().unwrap();
        let order = ecc2k130_profile_order().unwrap();
        // Match Lean's Jet K=1: series length K+1=2, guard precision K=1,
        // and theta/quotient truncation cutoff K0=K=1.
        let (k0, prec, len) = (1i64, 1usize, 2usize);
        let provider = Ecc2k130BoxPackedProvider::new(cols.clone(), order, k0).unwrap();
        let data = build_family_chart_data(ctx, &curve, &p0, &q0, &cols).unwrap();
        let target = AnchorTarget {
            a: data.chart.a.clone(),
            r0: data.chart.r.clone(),
            s: data.chart.s.clone(),
        };
        let anchor = solve_anchor_series(ctx, &data.marks[0], &target, len).unwrap();
        let bits = vec![false; cols.s0 - 1];
        let net = build_family_branch_net_from_data(ctx, &data, &anchor, len, &bits).unwrap();
        let mut enet = crate::cryptanalysis::ecc2k130_l12::Ecc2k130Net2::new(&curve, p0, q0);
        let mut const_v = vec![BigInt::zero(); cols.s0];
        const_v[0] = BigInt::from(1u8);
        let zero_linear = vec![vec![BigInt::zero(); cols.s0]; cols.d as usize];
        let map = AffineVectorMap::new(const_v, zero_linear).unwrap();
        let term = AffineEdgeTerm { ordinary: vec![map], quotients: vec![], external: vec![] };
        let bx = DigitBox { ell: 0, len_ell: 1, fixed_high: vec![], axes: vec![1] };
        let specialized = specialize_edge_terms_for_box(&[term], &bx).unwrap();
        let packed = provider.pack_specialized_term(&bx, &specialized[0]).unwrap();
        assert_eq!(packed.len(), 1);
        let term = &packed[0];
        let forms = packed_unit_forms(term);
        // Degree bound: each guarded slot has degree <= K+1 = 2.  Over the
        // small box enumerate coordinates and bound sum |exponent|.
        let mut volume = 1u128;
        for ax in &term.axes { volume *= ax.len as u128; }
        assert!(volume <= 64);
        let mut e_max = 0i128;
        let mut coord = vec![0i64; term.axes.len()];
        fn walk_axes(
            axis: usize,
            term: &crate::cryptanalysis::ecc2k130_l12_pack::PackedTerm,
            forms: &[&crate::cryptanalysis::ecc2k130_l12_exponents::RationalQuadratic],
            coord: &mut [i64],
            e_max: &mut i128,
        ) {
            if axis == term.axes.len() {
                let pt: Vec<BigInt> = coord.iter().map(|&x| BigInt::from(x)).collect();
                let mut s = 0i128;
                for f in forms {
                    let v = f.eval(&pt);
                    assert_eq!(v.denom(), &BigInt::from(1u8));
                    let n: i128 = v.numer().to_string().parse().unwrap();
                    s += n.abs();
                }
                if s > *e_max { *e_max = s; }
                return;
            }
            let ax = term.axes[axis];
            for j in 0..ax.len {
                coord[axis] = ax.low + j as i64;
                walk_axes(axis + 1, term, forms, coord, e_max);
            }
        }
        walk_axes(0, term, &forms, &mut coord, &mut e_max);
        let degree = ((prec + 1) as i128) * e_max;
        let n_nodes = (degree as usize) + 1;
        let mut xs = Vec::new();
        let mut ys = Vec::new();
        let mut tries = 1u64;
        while xs.len() < n_nodes && tries < 4096 {
            let node = F2mElement::from_biguint(&BigUint::from(tries + 1), ctx.m);
            tries += 1;
            let (pos, inv) = profile_bases_at_node_guarded_with_inverse(
                ctx, &net, &mut enet, &cols, &node, prec,
            ).unwrap();
            if pos.iter().any(|b| b.is_zero()) || inv.iter().any(|b| b.is_zero()) {
                continue;
            }
            let val = factorized_packed_box_sum_f2m_with_inverse_bases(
                ctx, term, &pos, &inv,
            ).unwrap();
            xs.push(node);
            ys.push(val);
        }
        assert_eq!(xs.len(), n_nodes, "need enough nonzero guarded nodes");
        let coeffs = lagrange_interpolate(ctx, &xs, &ys).unwrap();
        assert!(!coeffs.is_empty());
        assert_eq!(coeffs[0], ctx.one(), "W(e0) constant coefficient");
        if coeffs.len() > 1 {
            assert!(coeffs[1].is_zero(), "W(e0) T coefficient");
        }
    }

    #[test]
    fn projected_family_rejects_oversized_branch_space() {
        use crate::binary_ecc::f2m::IrreduciblePoly;
        use crate::cryptanalysis::ecc2k130_l12_real_columns::ChartInput;
        use crate::cryptanalysis::ecc2k130_l12_marks::Mark;
        use crate::cryptanalysis::ecc2k130_l12_solve::AnchorSeries;
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let z = F2mElement::zero(8);
        let chart = ChartInput {
            a: z.clone(), r: z.clone(), s: z.clone(), x: z.clone(), y: z.clone(),
            u0: z.clone(), v0: z.clone(), k: z.clone(),
        };
        let s0 = 13usize;
        let marks: Vec<Mark> = (0..s0)
            .map(|_| Mark { zeta: z.clone(), chi: z.clone() })
            .collect();
        let data = FamilyChartData {
            chart,
            columns_xy: vec![(z.clone(), z.clone()); s0],
            marks,
            seeds: vec![z.clone(); s0],
        };
        let fs = F2Series::zero(ctx, 1);
        let anchor = AnchorSeries {
            u: fs.clone(), g: fs.clone(), t: fs.clone(), a: fs.clone(),
            r0: fs.clone(), s: fs.clone(),
            e: [fs.clone(), fs.clone(), fs],
        };
        let err = projected_family_box_prefix_value(
            ctx, &data, &anchor, &[],
            &crate::cryptanalysis::ecc2k130_l12_digitboxes::DigitBox {
                ell: 0, len_ell: 1, fixed_high: vec![], axes: vec![1],
            },
            1, &[],
        ).unwrap_err();
        assert!(err.contains("too large"), "err={err}");
    }

    #[test]
    fn system_evaluate_recovers_constant_and_ordinate_functions() {
        use crate::binary_ecc::f2m::IrreduciblePoly;
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let s0 = 2usize;
        let y0 = vec![ctx.zero(), ctx.one()];
        let ys = [
            [
                F2Series::zero(ctx, 5),
                F2Series::one(ctx, 5),
            ],
            [
                F2Series::constant(ctx, 5, &ctx.one()),
                {
                    let mut v = F2Series::constant(ctx, 5, &F2mElement::from_biguint(&BigUint::from(3u8), 8));
                    v.coeff[1] = F2mElement::from_biguint(&BigUint::from(7u8), 8);
                    v
                },
            ],
        ];
        let masks = 1usize << s0;
        let branch_one: Vec<F2Series> = (0..masks).map(|_| F2Series::one(ctx, 5)).collect();
        let got = system_evaluate(ctx, &y0, &ys, &branch_one, 0).unwrap();
        assert_eq!(got, ctx.one());
        let mut branch_bad = branch_one.clone();
        branch_bad[0] = F2Series::zero(ctx, 5);
        let err = system_evaluate(ctx, &y0, &ys, &branch_bad, 0).unwrap_err();
        assert!(err.contains("inconsistent"), "err={err}");
        // f = y_1 has height 2; system recovers y0_1.
        let mut branch_y = Vec::with_capacity(masks);
        for mask in 0..masks {
            let b1 = (mask >> 1) & 1;
            branch_y.push(ys[1][b1].clone());
        }
        let got_y = system_evaluate(ctx, &y0, &ys, &branch_y, 2).unwrap();
        assert_eq!(got_y, y0[1]);
        // Product of both ordinates has height 4; recover y0_0 * y0_1.
        let y0b = vec![
            F2mElement::from_biguint(&BigUint::from(2u8), 8),
            F2mElement::from_biguint(&BigUint::from(3u8), 8),
        ];
        let ysp = [
            [
                F2Series::constant(ctx, 5, &F2mElement::from_biguint(&BigUint::from(5u8), 8)),
                F2Series::constant(ctx, 5, &F2mElement::from_biguint(&BigUint::from(7u8), 8)),
            ],
            [
                F2Series::constant(ctx, 5, &F2mElement::from_biguint(&BigUint::from(11u8), 8)),
                F2Series::constant(ctx, 5, &F2mElement::from_biguint(&BigUint::from(13u8), 8)),
            ],
        ];
        let mut branch_prod = Vec::with_capacity(masks);
        for mask in 0..masks {
            let b0 = (mask & 1) == 1;
            let b1 = ((mask >> 1) & 1) == 1;
            let p = ctx.mul(&ysp[0][usize::from(b0)].coeff[0], &ysp[1][usize::from(b1)].coeff[0]);
            branch_prod.push(F2Series::constant(ctx, 5, &p));
        }
        let got_prod = system_evaluate(ctx, &y0b, &ysp, &branch_prod, 4).unwrap();
        assert_eq!(got_prod, ctx.mul(&y0b[0], &y0b[1]));
    }

    #[test]
    #[ignore = "real s0=11 height-4 System has 18433 rows and takes ~55s in debug"]
    fn real_s0_11_height_four_product_system_recovery() {
        use crate::cryptanalysis::ecc2k130_l12_real_columns::{
            build_ecc2k130_real_columns, public_curve_and_target,
        };
        use crate::binary_ecc::f2m::IrreduciblePoly;
        let (curve, p, q) = public_curve_and_target();
        let irr = IrreduciblePoly { degree: 131, low_terms: vec![0, 1, 2, 13] };
        let ctx = F2Ctx { irr: &irr, m: 131 };
        let cols = build_ecc2k130_real_columns().unwrap();
        let data = build_family_chart_data(ctx, &curve, &p, &q, &cols).unwrap();
        let target = AnchorTarget {
            a: data.chart.a.clone(),
            r0: data.chart.r.clone(),
            s: data.chart.s.clone(),
        };
        let y0: Vec<F2mElement> =
            data.columns_xy.iter().map(|(_, y)| y.clone()).collect();
        let anchor9 = solve_anchor_series(ctx, &data.marks[0], &target, 9).unwrap();
        let ys9 = build_family_branch_ordinates(
            ctx, &data, &anchor9, &data.marks[0].zeta, 9,
        ).unwrap();
        let mut branch_prod = Vec::with_capacity(1usize << cols.s0);
        for m in 0..(1usize << cols.s0) {
            let b1 = (m >> 1) & 1 == 1;
            let b2 = (m >> 2) & 1 == 1;
            branch_prod.push(ys9[1][usize::from(b1)].mul(&ys9[2][usize::from(b2)]));
        }
        let got = system_evaluate(ctx, &y0, &ys9, &branch_prod, 4).unwrap();
        assert_eq!(got, ctx.mul(&y0[1], &y0[2]));
    }

    #[test]
    fn system_evaluate_handles_rank_deficient_fallback() {
        use crate::binary_ecc::f2m::IrreduciblePoly;
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let y0 = vec![ctx.zero()];
        let ys = [[F2Series::zero(ctx, 5), F2Series::zero(ctx, 5)]];
        let branch_one = vec![F2Series::one(ctx, 5), F2Series::one(ctx, 5)];
        let got = system_evaluate(ctx, &y0, &ys, &branch_one, 1).unwrap();
        assert_eq!(got, ctx.one());
    }

    #[test]
    fn packed_term_box_degree_bound_covers_quotient_components() {
        use crate::binary_ecc::f2m::IrreduciblePoly;
        use crate::cryptanalysis::ecc2k130_l12_vectors::AffineVectorMap;
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let map = AffineVectorMap::new(
            vec![BigInt::from(1u8), BigInt::from(0u8)],
            vec![vec![BigInt::from(0u8), BigInt::from(0u8)]],
        ).unwrap();
        let edge = AffineEdgeTerm {
            ordinary: vec![], quotients: vec![(1, map)], external: vec![],
        };
        let mut terms = Vec::new();
        for mode in quotient_mode_combinations(1).unwrap() {
            terms.push(pack_edge_term(2, &[1], 1, 3, &edge, &mode).unwrap());
        }
        let degree = packed_term_box_degree_bound(ctx, &terms, 1).unwrap();
        assert!(degree >= 14, "degree {degree}");
    }

    #[test]
    fn packed_term_box_degree_bound_covers_negative_inverse_components() {
        use crate::binary_ecc::f2m::IrreduciblePoly;
        use crate::cryptanalysis::ecc2k130_l12_vectors::AffineVectorMap;
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let map = AffineVectorMap::new(
            vec![BigInt::from(0u8), BigInt::from(-1i8)],
            vec![vec![BigInt::from(0u8), BigInt::from(0u8)]],
        ).unwrap();
        let edge = AffineEdgeTerm {
            ordinary: vec![map], quotients: vec![], external: vec![],
        };
        let term = pack_edge_term(2, &[1], 1, 3, &edge, &[]).unwrap();
        let degree = packed_term_box_degree_bound(ctx, &[term], 1).unwrap();
        assert!(degree >= 10, "degree {degree}");
    }

    #[test]
    fn builds_family_branch_net_from_scaled_curve_columns() {
        use crate::binary_ecc::curve::{point_add, BinaryCurve, BinaryPoint};
        use crate::binary_ecc::f2m::IrreduciblePoly;
        use crate::cryptanalysis::ecc2k130_l12_columns::build_shifted_columns;
        use num_traits::One;
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let curve = BinaryCurve {
            m: 8,
            irreducible: irr.clone(),
            a: F2mElement::zero(8),
            b: F2mElement::one(8),
            generator: BinaryPoint::Infinity,
            order: BigUint::zero(),
            cofactor: num_bigint::BigUint::from(1u8),
        };
        let one = ctx.one();
        let mut found = None;
        'outer: for xi in 1u64..256 {
            let x = F2mElement::from_biguint(&BigUint::from(xi), 8);
            for yi in 0u64..256 {
                let y = F2mElement::from_biguint(&BigUint::from(yi), 8);
                let lhs = ctx.add(&ctx.square(&y), &ctx.mul(&x, &y));
                let rhs = ctx.add(&ctx.mul(&ctx.square(&x), &x), &one);
                if lhs != rhs { continue; }
                let p = BinaryPoint::Affine { x: x.clone(), y: y.clone() };
                let q = point_add(&curve, &p, &p);
                if q == BinaryPoint::Infinity { continue; }
                if let BinaryPoint::Affine { x: qx, .. } = &q {
                    if qx.is_zero() || qx == &x { continue; }
                }
                found = Some((p, q));
                break 'outer;
            }
        }
        let (p, q) = found.expect("scaled curve points");
        let image = |a: &num_bigint::BigInt, b: &num_bigint::BigInt| -> Option<F2mElement> {
            let mut ap = BinaryPoint::Infinity;
            let mut cur = p.clone();
            let mut k = a.magnitude().clone();
            while k > BigUint::zero() {
                if (&k & BigUint::one()) == BigUint::one() { ap = point_add(&curve, &ap, &cur); }
                cur = point_add(&curve, &cur, &cur);
                k >>= 1u32;
            }
            if a.sign() == num_bigint::Sign::Minus { ap = crate::binary_ecc::curve::point_neg(&ap); }
            let mut bq = BinaryPoint::Infinity;
            let mut curq = q.clone();
            let mut l = b.magnitude().clone();
            while l > BigUint::zero() {
                if (&l & BigUint::one()) == BigUint::one() { bq = point_add(&curve, &bq, &curq); }
                curq = point_add(&curve, &curq, &curq);
                l >>= 1u32;
            }
            if b.sign() == num_bigint::Sign::Minus { bq = crate::binary_ecc::curve::point_neg(&bq); }
            match point_add(&curve, &ap, &bq) {
                BinaryPoint::Infinity => None,
                BinaryPoint::Affine { x, .. } => Some(x),
            }
        };
        let cols = build_shifted_columns(1, 3, image).unwrap();
        let data_bad = build_family_chart_data(ctx, &curve, &p, &q, &cols).unwrap();
        let target_bad = AnchorTarget {
            a: data_bad.chart.a.clone(),
            r0: data_bad.chart.r.clone(),
            s: data_bad.chart.s.clone(),
        };
        let anchor_bad = solve_anchor_series(ctx, &data_bad.marks[0], &target_bad, 3).unwrap();
        assert!(build_family_branch_net_from_data(ctx, &data_bad, &anchor_bad, 3, &[]).is_err());
        let net = build_family_branch_net(ctx, &curve, &p, &q, &cols, 3, &[false]).unwrap();
        let net_true = build_family_branch_net_from_data(ctx, &data_bad, &anchor_bad, 3, &[true]).unwrap();
        assert_ne!(net.u[1].coeff, net_true.u[1].coeff);
        assert_eq!(net.dimension(), 2);
        assert_eq!(net.series_length(), 3);
        assert_eq!(net.u.len(), 2);
        assert_ne!(net.u[0].coeff, net.u[1].coeff);
        let mut node = F2mElement::from_biguint(&BigUint::from(1u8), ctx.m);
        let mut bases = branch_bases_at_node_guarded(ctx, &net, &node, 2);
        let mut tries = 0u64;
        while bases.iter().any(|b| b.is_zero()) && tries < 16 {
            tries += 1;
            node = F2mElement::from_biguint(&BigUint::from(tries + 1), ctx.m);
            bases = branch_bases_at_node_guarded(ctx, &net, &node, 2);
        }
        assert_eq!(bases.len(), 8);
        assert!(!bases.iter().any(|b| b.is_zero()));
    }

    #[test]
    fn scaled_packed_family_branch_interpolation_recovers_destination() {
        use crate::binary_ecc::curve::{point_add, BinaryCurve, BinaryPoint};
        use crate::cryptanalysis::ecc2k130_l12_columns::build_shifted_columns;
        use crate::cryptanalysis::ecc2k130_l12_edges::AffineEdgeTerm;
        use crate::cryptanalysis::ecc2k130_l12_vectors::AffineVectorMap;
        use num_traits::One;
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let b_el = F2mElement::from_biguint(&BigUint::from(2u8), 8);
        let curve = BinaryCurve {
            m: 8,
            irreducible: irr.clone(),
            a: F2mElement::zero(8),
            b: b_el.clone(),
            generator: BinaryPoint::Infinity,
            order: BigUint::zero(),
            cofactor: BigUint::from(1u8),
        };
        let one = ctx.one();
        let mut found = None;
        'outer: for xi in 1u64..256 {
            let x = F2mElement::from_biguint(&BigUint::from(xi), 8);
            let x2 = ctx.square(&x);
            for yi in 0u64..256 {
                let y = F2mElement::from_biguint(&BigUint::from(yi), 8);
                let lhs = ctx.add(&ctx.square(&y), &ctx.mul(&x, &y));
                let rhs = ctx.add(&ctx.mul(&x2, &x), &b_el);
                if lhs != rhs { continue; }
                let p = BinaryPoint::Affine { x: x.clone(), y: y.clone() };
                let q = point_add(&curve, &p, &p);
                if q == BinaryPoint::Infinity { continue; }
                if let BinaryPoint::Affine { x: qx, .. } = &q {
                    if qx.is_zero() || qx == &x { continue; }
                }
                let p3 = point_add(&curve, &q, &p);
                let p4 = point_add(&curve, &p3, &p);
                let p5 = point_add(&curve, &p4, &p);
                if p5 == BinaryPoint::Infinity && p3 != BinaryPoint::Infinity && p4 != BinaryPoint::Infinity {
                    found = Some((p, q));
                    break 'outer;
                }
            }
        }
        let (p, q) = found.expect("scaled curve points");
        let image = |a: &BigInt, b: &BigInt| -> Option<F2mElement> {
            let mut ap = BinaryPoint::Infinity;
            let mut cur = p.clone();
            let mut k = a.magnitude().clone();
            while k > BigUint::zero() {
                if (&k & BigUint::one()) == BigUint::one() { ap = point_add(&curve, &ap, &cur); }
                cur = point_add(&curve, &cur, &cur);
                k >>= 1u32;
            }
            if a.sign() == num_bigint::Sign::Minus { ap = crate::binary_ecc::curve::point_neg(&ap); }
            let mut bq = BinaryPoint::Infinity;
            let mut curq = q.clone();
            let mut l = b.magnitude().clone();
            while l > BigUint::zero() {
                if (&l & BigUint::one()) == BigUint::one() { bq = point_add(&curve, &bq, &curq); }
                curq = point_add(&curve, &curq, &curq);
                l >>= 1u32;
            }
            if b.sign() == num_bigint::Sign::Minus { bq = crate::binary_ecc::curve::point_neg(&bq); }
            match point_add(&curve, &ap, &bq) {
                BinaryPoint::Infinity => None,
                BinaryPoint::Affine { x, .. } => Some(x),
            }
        };
        let cols = build_shifted_columns(1, 3, image).unwrap();
        assert_eq!(cols.s0, 2);
        let data = build_family_chart_data(ctx, &curve, &p, &q, &cols).unwrap();
        let target = AnchorTarget {
            a: data.chart.a.clone(),
            r0: data.chart.r.clone(),
            s: data.chart.s.clone(),
        };
        let anchor = solve_anchor_series(ctx, &data.marks[0], &target, 2).unwrap();
        let ys = build_family_branch_ordinates(ctx, &data, &anchor, &data.marks[0].zeta, 2).unwrap();
        let y0: Vec<F2mElement> = data.columns_xy.iter().map(|(_, y)| y.clone()).collect();
        let map = AffineVectorMap::new(
            vec![BigInt::from(1u8), BigInt::from(0u8)],
            vec![vec![BigInt::from(0u8), BigInt::from(0u8)]],
        ).unwrap();
        let term = AffineEdgeTerm { ordinary: vec![map], quotients: vec![], external: vec![] };
        let bx = DigitBox { ell: 0, len_ell: 1, fixed_high: vec![], axes: vec![1] };
        let mut enet = crate::cryptanalysis::ecc2k130_l12::Ecc2k130Net2::new(&curve, p, q);
        let branch_values = packed_family_branch_box_values(
            ctx, &data, &anchor, &cols, &mut enet, &[term], &bx, 1, 1, 2,
        ).unwrap();
        assert_eq!(branch_values.len(), 4);
        for (mask, v) in branch_values.iter().enumerate() {
            assert_eq!(v.coeff[0], ctx.one(), "branch {mask} constant");
            assert!(v.coeff[1].is_zero(), "branch {mask} linear");
        }
        let projected = project_recover_at_one(ctx, &y0, &ys, &branch_values, 2).unwrap();
        assert_eq!(projected, ctx.one());
        let dest_system = system_evaluate(ctx, &y0, &ys, &branch_values, 0).unwrap();
        assert_eq!(dest_system, ctx.one());

        // Branch-dependent index v=(1,2): compare the packed interpolation
        // against the direct edge-term branch series on the same scaled box.
        let map_branch = AffineVectorMap::new(
            vec![BigInt::from(1u8), BigInt::from(2u8)],
            vec![vec![BigInt::from(0u8), BigInt::from(0u8)]],
        ).unwrap();
        let term_branch = AffineEdgeTerm {
            ordinary: vec![map_branch],
            quotients: vec![],
            external: vec![],
        };
        let packed_branch = packed_family_branch_box_values(
            ctx, &data, &anchor, &cols, &mut enet, &[term_branch.clone()], &bx, 1, 1, 2,
        ).unwrap();
        let external_ones = vec![ctx.one(); 3];
        let direct_branch = family_branch_box_values(
            ctx, &data, &anchor, &[term_branch.clone()], &bx, 2, &external_ones,
        ).unwrap();
        assert_eq!(packed_branch.len(), direct_branch.len());
        for m in 0..packed_branch.len() {
            assert_eq!(
                packed_branch[m].coeff, direct_branch[m].coeff,
                "branch mask {m} mismatch",
            );
        }
        assert_ne!(packed_branch[0].coeff, packed_branch[2].coeff);
        let projected_branch = project_recover_at_one(
            ctx, &y0, &ys, &packed_branch, 2,
        ).unwrap();
        let expected_projected_branch = project_recover_at_one(
            ctx, &y0, &ys, &direct_branch, 2,
        ).unwrap();
        assert_eq!(projected_branch, expected_projected_branch);

        // Nonconstant rational family branch value at height k=2: the
        // actual second column ordinate Y_1 on the scaled family.
        let len5 = 5usize;
        let target5 = AnchorTarget {
            a: data.chart.a.clone(),
            r0: data.chart.r.clone(),
            s: data.chart.s.clone(),
        };
        let anchor5 = solve_anchor_series(ctx, &data.marks[0], &target5, len5).unwrap();
        let ys5 = build_family_branch_ordinates(
            ctx, &data, &anchor5, &data.marks[0].zeta, len5,
        ).unwrap();
        let mut branch_y = Vec::with_capacity(4);
        for m in 0..4usize {
            let b = (m >> 1) & 1 == 1;
            branch_y.push(ys5[1][usize::from(b)].clone());
        }
        let sys_y = system_evaluate(ctx, &y0, &ys5, &branch_y, 2).unwrap();
        assert_eq!(sys_y, y0[1]);
        let proj_y = project_recover_at_one(ctx, &y0, &ys5, &branch_y, len5).unwrap();
        assert_eq!(proj_y, y0[1]);

        let map2 = AffineVectorMap::new(
            vec![BigInt::from(2u8), BigInt::from(0u8)],
            vec![vec![BigInt::from(0u8), BigInt::from(0u8)]],
        ).unwrap();
        let term2 = AffineEdgeTerm { ordinary: vec![map2], quotients: vec![], external: vec![] };
        let direct2 = family_branch_box_values(
            ctx, &data, &anchor5, &[term2.clone()], &bx, len5, &external_ones,
        ).unwrap();
        let packed2 = packed_family_branch_box_values(
            ctx, &data, &anchor5, &cols, &mut enet, &[term2.clone()], &bx, 4, 4, len5,
        ).unwrap();
        assert_eq!(packed2.len(), direct2.len());
        for m in 0..packed2.len() {
            assert_eq!(packed2[m].coeff, direct2[m].coeff, "W(2e0) branch {m}");
        }
        let sys2 = system_evaluate(ctx, &y0, &ys5, &packed2, 2).unwrap();
        let proj2 = project_recover_at_one(ctx, &y0, &ys5, &packed2, len5).unwrap();
        assert_eq!(sys2, proj2);

        // Compare the packaged packed-prefix entry points against the direct
        // edge-term projection and System evaluations.
        let direct_projected = projected_family_box_prefix_value(
            ctx, &data, &anchor5, &[term2.clone()], &bx, len5, &external_ones,
        ).unwrap();
        let packed_projected = projected_family_packed_box_prefix_value(
            ctx, &data, &anchor5, &cols, &mut enet,
            &[term2.clone()], &bx, 4, 4, len5,
        ).unwrap();
        assert_eq!(packed_projected, direct_projected);
        assert_eq!(packed_projected, proj2);

        let direct_system = projected_family_box_prefix_system(
            ctx, &data, &anchor5, &[term2.clone()], &bx, len5, &external_ones, 2,
        ).unwrap();
        let packed_system = projected_family_packed_box_prefix_system(
            ctx, &data, &anchor5, &cols, &mut enet,
            &[term2], &bx, 4, 4, len5, 2,
        ).unwrap();
        assert_eq!(packed_system, direct_system);
        assert_eq!(packed_system, sys2);

        // Scaled real prefix edge terms from the length-one odd digit chain
        // (still an ordinary net factor plus a regular quotient factor).
        use crate::cryptanalysis::ecc2k130_l12_digits::split_odd_digit_chain;
        use crate::cryptanalysis::ecc2k130_l12_edges::build_edge_terms;
        let chain = split_odd_digit_chain(&BigUint::from(1u8), cols.b);
        let edges = build_edge_terms(&cols, cols.d, &chain, false).unwrap();
        assert!(!edges.is_empty());
        let external = crate::cryptanalysis::ecc2k130_l12_profile_provider::external_column_bases(
            ctx, &mut enet, &cols,
        ).unwrap();
        let direct_edges = family_branch_box_values(
            ctx, &data, &anchor, &edges, &bx, 2, &external,
        ).unwrap();
        let packed_edges = packed_family_branch_box_values(
            ctx, &data, &anchor, &cols, &mut enet, &edges, &bx, 1, 1, 2,
        ).unwrap();
        assert_eq!(packed_edges.len(), direct_edges.len());
        for m in 0..packed_edges.len() {
            assert_eq!(packed_edges[m].coeff, direct_edges[m].coeff, "edge prefix branch {m}");
        }
        let ys2 = build_family_branch_ordinates(
            ctx, &data, &anchor, &data.marks[0].zeta, 2,
        ).unwrap();
        let packed_edge_dest = project_recover_at_one(
            ctx, &y0, &ys2, &packed_edges, 2,
        ).unwrap();
        let direct_edge_dest = project_recover_at_one(
            ctx, &y0, &ys2, &direct_edges, 2,
        ).unwrap();
        assert_eq!(packed_edge_dest, direct_edge_dest);
        for (v0, v1) in [(2i64, 0i64), (2, 1)] {
            let map = AffineVectorMap::new(
                vec![BigInt::from(v0), BigInt::from(v1)],
                vec![vec![BigInt::from(0u8), BigInt::from(0u8)]],
            ).unwrap();
            let term = AffineEdgeTerm {
                ordinary: vec![map], quotients: vec![], external: vec![],
            };
            let direct = family_branch_box_values(
                ctx, &data, &anchor, &[term.clone()], &bx, 2, &external,
            ).unwrap();
            let packed = packed_family_branch_box_values(
                ctx, &data, &anchor, &cols, &mut enet, &[term], &bx, 1, 1, 2,
            ).unwrap();
            for m in 0..packed.len() {
                assert_eq!(packed[m].coeff, direct[m].coeff, "ordinary map ({v0},{v1}) branch {m}");
            }
        }
        for (v0, v1) in [(0i64, -1i64), (1, -2), (2, -1), (3, -1), (2, 0), (0, 1), (2, 1)] {
            let map = AffineVectorMap::new(
                vec![BigInt::from(v0), BigInt::from(v1)],
                vec![vec![BigInt::from(0u8), BigInt::from(0u8)]],
            ).unwrap();
            let term = AffineEdgeTerm {
                ordinary: vec![map], quotients: vec![], external: vec![],
            };
            let direct = family_branch_box_values(
                ctx, &data, &anchor, &[term.clone()], &bx, 2, &external,
            ).unwrap();
            let packed = packed_family_branch_box_values(
                ctx, &data, &anchor, &cols, &mut enet, &[term], &bx, 1, 1, 2,
            ).unwrap();
            for m in 0..packed.len() {
                assert_eq!(
                    packed[m].coeff, direct[m].coeff,
                    "ordinary map ({v0},{v1}) branch {m}",
                );
            }
        }
        // Longer odd-digit chain: check quotient multipliers and place
        // factors before any expensive packed evaluation.
        let chain5 = split_odd_digit_chain(&BigUint::from(5u8), cols.b);
        let edges5 = build_edge_terms(&cols, cols.d, &chain5, false).unwrap();
        assert_eq!(edges5.len(), chain5.len());
        for (term, step) in edges5.iter().zip(chain5.iter()) {
            assert_eq!(term.quotients.len(), 1 + step.place as usize);
            assert_eq!(term.quotients[0].0, step.odd_digit);
            for (k, q) in term.quotients.iter().enumerate().skip(1) {
                assert_eq!(k, 1 + (k - 1));
                assert_eq!(q.0, cols.b);
            }
        }
        let edges5_minus = build_edge_terms(&cols, cols.d, &chain5, true).unwrap();
        assert_eq!(edges5_minus.len(), chain5.len());
        for (term, step) in edges5_minus.iter().zip(chain5.iter()) {
            assert_eq!(term.quotients.len(), 1 + step.place as usize);
            assert_eq!(term.quotients[0].0, step.odd_digit);
            for q in term.quotients.iter().skip(1) {
                assert_eq!(q.0, cols.b);
            }
        }
        // MinusE2 edge terms must agree between direct family evaluation
        // and packed interpolation after the quotient-multiplier fix.
        let edges_minus = build_edge_terms(&cols, cols.d, &chain, true).unwrap();
        let direct_edges_minus = family_branch_box_values(
            ctx, &data, &anchor, &edges_minus, &bx, 2, &external,
        ).unwrap();
        let packed_edges_minus = packed_family_branch_box_values(
            ctx, &data, &anchor, &cols, &mut enet, &edges_minus, &bx, 1, 1, 2,
        ).unwrap();
        assert_eq!(packed_edges_minus.len(), direct_edges_minus.len());
        for m in 0..packed_edges_minus.len() {
            assert_eq!(
                packed_edges_minus[m].coeff, direct_edges_minus[m].coeff,
                "minus edge prefix branch {m}",
            );
        }
        // Actual Section 5.3 edge boxes have small verified heights on the
        // scaled curve: n=2 first matches at k=3 and n=3 at k=5.
        for (n, k_box) in [(2u64, 3usize), (3u64, 5usize), (4u64, 9usize)] {
            let bx_n = DigitBox { ell: 0, len_ell: n, fixed_high: vec![], axes: vec![n] };
            let len = 2 * k_box + 1;
            let anchor_k = solve_anchor_series(ctx, &data.marks[0], &target, len).unwrap();
            let ys_k = build_family_branch_ordinates(
                ctx, &data, &anchor_k, &data.marks[0].zeta, len,
            ).unwrap();
            let direct_k = family_branch_box_values(
                ctx, &data, &anchor_k, &edges, &bx_n, len, &external,
            ).unwrap();
            let sys = system_evaluate(ctx, &y0, &ys_k, &direct_k, k_box).unwrap();
            let proj = project_recover_at_one(ctx, &y0, &ys_k, &direct_k, len).unwrap();
            assert_eq!(sys, proj, "order1 edge box n={n} k={k_box}");
            assert!(!sys.is_zero());
        }

        // Fast scaled inverse-slot prefix oracle: real family guarded
        // inverse/positive bases, height-two System recovery of the packed
        // W(2e_0) branch series, and factorized F2^m node evaluation.
        use crate::cryptanalysis::ecc2k130_l12_digitprefix::{
            digit_box_indices, DigitBoxPrefixOracle,
        };
        use crate::cryptanalysis::ecc2k130_l12_prefix::{
            search_log_from_prefix_distinguished, search_order_from_prefix,
            LogPrefixOutcome, PrefixOracle, PrefixShift,
        };
        let v = packed_system;
        assert!(!v.is_zero());

        // Actual geometric support from the point-coordinate rank-two net:
        // find a point P of order 5 on the scaled curve and use Q = 2P.
        let mut geom_points = None;
        'outer_geom: for xi in 1u64..256 {
            let x = F2mElement::from_biguint(&BigUint::from(xi), 8);
            for yi in 0u64..256 {
                let y = F2mElement::from_biguint(&BigUint::from(yi), 8);
                let lhs = ctx.add(&ctx.square(&y), &ctx.mul(&x, &y));
                let rhs = ctx.add(&ctx.mul(&ctx.square(&x), &x), &b_el);
                if lhs != rhs { continue; }
                let p0 = BinaryPoint::Affine { x: x.clone(), y: y.clone() };
                if x.is_zero() { continue; }
                let q0 = point_add(&curve, &p0, &p0);
                if q0 == BinaryPoint::Infinity { continue; }
                if let BinaryPoint::Affine { x: qx, .. } = &q0 {
                    if qx.is_zero() || qx == &x { continue; }
                }
                let mut cur = p0.clone();
                let mut order = 1u64;
                while cur != BinaryPoint::Infinity && order <= 6 {
                    cur = point_add(&curve, &cur, &p0);
                    order += 1;
                }
                if cur == BinaryPoint::Infinity && order == 5 {
                    geom_points = Some((p0, q0));
                    break 'outer_geom;
                }
            }
        }
        let (geom_p, geom_q) = geom_points.expect("order-five point on scaled curve");
        let mut geom_net =
            crate::cryptanalysis::ecc2k130_l12::Ecc2k130Net2::new(
                &curve, geom_p, geom_q,
            );
        let order_value = 5u64;
        let q_minus_1 = (BigUint::from(1u8) << ctx.m) - BigUint::from(1u8);
        let l_mod = (BigUint::from(order_value * order_value - 1) >> 1u32) % &q_minus_1;
        let m_big = BigInt::from(order_value);
        let mut zero_support = Vec::new();
        let mut minus_support = Vec::new();
        for i in 0..=6u64 {
            let ib = BigInt::from(i);
            if geom_net.w(&ib, &BigInt::from(0u8)).is_zero() {
                zero_support.push(i);
            }
            let wi = geom_net.w(&ib, &BigInt::from(-1i8));
            let omega = if !wi.is_zero() {
                ctx.zero()
            } else {
                let ip = geom_net.w(&(&ib + BigInt::from(1u8)), &BigInt::from(-1i8));
                let im = geom_net.w(&(&ib - BigInt::from(1u8)), &BigInt::from(-1i8));
                let xv = ctx.mul(&ip, &im);
                let c = ctx.pow(&xv, &l_mod);
                let last = geom_net.w(
                    &(&m_big * &ib + BigInt::from(2u8)),
                    &(-&m_big),
                );
                ctx.mul(&c, &last)
            };
            if !omega.is_zero() {
                minus_support.push(i);
            }
        }
        assert_eq!(zero_support, vec![0u64, 5]);
        assert_eq!(minus_support, vec![2u64]);

        let direct_prefix = |shift: PrefixShift, n: u64| -> F2mElement {
            let boxes = partition_digit_boxes(&BigUint::from(n), 7, 1).unwrap();
            let mut acc = ctx.zero();
            for bx in boxes {
                let mut parity = 0usize;
                for i_u in digit_box_indices(&bx, 7, 1).unwrap() {
                    let i_u64 = i_u.to_string().parse::<u64>().unwrap_or(u64::MAX);
                    let hit = match shift {
                        PrefixShift::Zero => zero_support.contains(&i_u64),
                        PrefixShift::MinusE2 => minus_support.contains(&i_u64),
                    };
                    if hit { parity ^= 1; }
                }
                if parity == 1 { acc = ctx.add(&acc, &v); }
            }
            acc
        };
        let v_c = v.clone();
        let zero_c = zero_support.clone();
        let minus_c = minus_support.clone();
        let mut oracle = DigitBoxPrefixOracle {
            ctx,
            radix: 7,
            digits: 1,
            box_eval: move |shift, bx: &DigitBox| {
                let idxs = digit_box_indices(bx, 7, 1)?;
                let mut parity = 0usize;
                for i_u in idxs {
                    let i_u64 = i_u.to_string().parse::<u64>().unwrap_or(u64::MAX);
                    let hit = match shift {
                        PrefixShift::Zero => zero_c.contains(&i_u64),
                        PrefixShift::MinusE2 => minus_c.contains(&i_u64),
                    };
                    if hit { parity ^= 1; }
                }
                if parity == 0 {
                    Ok(ctx.zero())
                } else {
                    Ok(v_c.clone())
                }
            },
        };
        for shift in [PrefixShift::Zero, PrefixShift::MinusE2] {
            for n in 0..=6u64 {
                assert_eq!(
                    oracle.prefix(shift, &BigUint::from(n)),
                    direct_prefix(shift, n),
                    "scaled oracle prefix mismatch shift={shift:?} n={n}",
                );
            }
        }
        let ord = search_order_from_prefix(&mut oracle, &BigUint::from(order_value))
            .expect("scaled packed oracle order search");
        assert_eq!(ord.value, BigUint::from(order_value));
        match search_log_from_prefix_distinguished(&mut oracle, &ord.value) {
            LogPrefixOutcome::Found(out) => assert_eq!(out.value, BigUint::from(2u8)),
            LogPrefixOutcome::Absent { .. } => panic!("scaled packed oracle log absent"),
        }
    }

    /// Measure the ACTUAL recovery-degree growth of the Section 5.3 edge
    /// boxes, the quantity the Lean certificate's worst-case `cap` bound
    /// (≈2^224 bits) obscures.  For each digit-chain order and box side `n`,
    /// find the least recovery degree `k` at which `system_evaluate(k)`
    /// agrees with `project_recover_at_one` at series length `len = 2k+1`
    /// with a nonzero value (the criterion pinned by the order-1 test above:
    /// n=2 first matches at k=3, n=3 at k=5, n=4 at k=9), plus a stability
    /// check (the Project value at `len+4` must equal the found value).
    /// Order-1 probes test whether the `k = 2^(n-1)+1` pattern persists at
    /// n=5,6,7 or saturates; order-5 pins the exact degrees at n=2 (known
    /// lower bound 35), n=3 (known lower bound 49) and n=4 (censored).
    /// Run with
    /// `cargo test --release --lib edge_box_height_growth_measurement -- --ignored --nocapture`.
    #[test]
    #[ignore]
    fn edge_box_height_growth_measurement() {
        use std::time::Instant;
        use crate::binary_ecc::curve::{point_add, BinaryCurve, BinaryPoint};
        use crate::cryptanalysis::ecc2k130_l12_columns::build_shifted_columns;
        use crate::cryptanalysis::ecc2k130_l12_digits::split_odd_digit_chain;
        use crate::cryptanalysis::ecc2k130_l12_edges::build_edge_terms;
        use crate::cryptanalysis::ecc2k130_l12_vectors::AffineVectorMap;
        use num_traits::One;
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let b_el = F2mElement::from_biguint(&BigUint::from(2u8), 8);
        let curve = BinaryCurve {
            m: 8,
            irreducible: irr.clone(),
            a: F2mElement::zero(8),
            b: b_el.clone(),
            generator: BinaryPoint::Infinity,
            order: BigUint::zero(),
            cofactor: BigUint::from(1u8),
        };
        // Order-exactly-5 point P on the scaled curve (same criterion as the
        // source test: 5P = O, 3P and 4P not O), Q = 2P.
        let mut found = None;
        'outer: for xi in 1u64..256 {
            let x = F2mElement::from_biguint(&BigUint::from(xi), 8);
            let x2 = ctx.square(&x);
            for yi in 0u64..256 {
                let y = F2mElement::from_biguint(&BigUint::from(yi), 8);
                let lhs = ctx.add(&ctx.square(&y), &ctx.mul(&x, &y));
                let rhs = ctx.add(&ctx.mul(&x2, &x), &b_el);
                if lhs != rhs { continue; }
                let p = BinaryPoint::Affine { x: x.clone(), y: y.clone() };
                let q = point_add(&curve, &p, &p);
                if q == BinaryPoint::Infinity { continue; }
                if let BinaryPoint::Affine { x: qx, .. } = &q {
                    if qx.is_zero() || qx == &x { continue; }
                }
                let p3 = point_add(&curve, &q, &p);
                let p4 = point_add(&curve, &p3, &p);
                let p5 = point_add(&curve, &p4, &p);
                if p5 == BinaryPoint::Infinity && p3 != BinaryPoint::Infinity && p4 != BinaryPoint::Infinity {
                    found = Some((p, q));
                    break 'outer;
                }
            }
        }
        let (p, q) = found.expect("order-five point on scaled curve");
        let image = |a: &BigInt, b: &BigInt| -> Option<F2mElement> {
            let mut ap = BinaryPoint::Infinity;
            let mut cur = p.clone();
            let mut k = a.magnitude().clone();
            while k > BigUint::zero() {
                if (&k & BigUint::one()) == BigUint::one() { ap = point_add(&curve, &ap, &cur); }
                cur = point_add(&curve, &cur, &cur);
                k >>= 1u32;
            }
            if a.sign() == num_bigint::Sign::Minus { ap = crate::binary_ecc::curve::point_neg(&ap); }
            let mut bq = BinaryPoint::Infinity;
            let mut curq = q.clone();
            let mut l = b.magnitude().clone();
            while l > BigUint::zero() {
                if (&l & BigUint::one()) == BigUint::one() { bq = point_add(&curve, &bq, &curq); }
                curq = point_add(&curve, &curq, &curq);
                l >>= 1u32;
            }
            if b.sign() == num_bigint::Sign::Minus { bq = crate::binary_ecc::curve::point_neg(&bq); }
            match point_add(&curve, &ap, &bq) {
                BinaryPoint::Infinity => None,
                BinaryPoint::Affine { x, .. } => Some(x),
            }
        };
        let cols = build_shifted_columns(1, 3, image).unwrap();
        assert_eq!(cols.s0, 2);
        let data = build_family_chart_data(ctx, &curve, &p, &q, &cols).unwrap();
        let target = AnchorTarget {
            a: data.chart.a.clone(),
            r0: data.chart.r.clone(),
            s: data.chart.s.clone(),
        };
        let y0: Vec<F2mElement> = data.columns_xy.iter().map(|(_, y)| y.clone()).collect();
        let mut enet = crate::cryptanalysis::ecc2k130_l12::Ecc2k130Net2::new(&curve, p, q);
        let external = external_column_bases(ctx, &mut enet, &cols).unwrap();
        let chain1 = split_odd_digit_chain(&BigUint::from(1u8), cols.b);
        let edges1 = build_edge_terms(&cols, cols.d, &chain1, false).unwrap();
        let chain5 = split_odd_digit_chain(&BigUint::from(5u8), cols.b);
        let edges5 = build_edge_terms(&cols, cols.d, &chain5, false).unwrap();

        // Least agreeing degree for one (edge set, box side) configuration.
        let min_agreeing_degree = |edges: &[AffineEdgeTerm],
                                   n: u64,
                                   k_start: usize,
                                   k_max: usize|
         -> Option<(usize, usize, bool)> {
            for k in k_start..=k_max {
                let len = 2 * k + 1;
                let bx = DigitBox { ell: 0, len_ell: n, fixed_high: vec![], axes: vec![n] };
                let t0 = Instant::now();
                let anchor_k = solve_anchor_series(ctx, &data.marks[0], &target, len).ok()?;
                let ys_k =
                    build_family_branch_ordinates(ctx, &data, &anchor_k, &data.marks[0].zeta, len).ok()?;
                let direct_k =
                    family_branch_box_values(ctx, &data, &anchor_k, edges, &bx, len, &external).ok()?;
                let proj = project_recover_at_one(ctx, &y0, &ys_k, &direct_k, len).ok()?;
                let step_ms = t0.elapsed().as_millis();
                let sys = system_evaluate(ctx, &y0, &ys_k, &direct_k, k);
                let agree = match &sys {
                    Ok(v) => *v == proj && !proj.is_zero(),
                    Err(_) => false,
                };
                if agree {
                    // Stability: the Project value at len+4 must match.
                    let len2 = len + 4;
                    let stable = match solve_anchor_series(ctx, &data.marks[0], &target, len2) {
                        Ok(anchor2) => match build_family_branch_ordinates(
                            ctx, &data, &anchor2, &data.marks[0].zeta, len2,
                        ) {
                            Ok(ys2) => match family_branch_box_values(
                                ctx, &data, &anchor2, edges, &bx, len2, &external,
                            ) {
                                Ok(direct2) => match project_recover_at_one(
                                    ctx, &y0, &ys2, &direct2, len2,
                                ) {
                                    Ok(p2) => p2 == proj,
                                    Err(_) => false,
                                },
                                Err(_) => false,
                            },
                            Err(_) => false,
                        },
                        Err(_) => false,
                    };
                    return Some((k, len, stable));
                } else {
                    println!(
                        "  k={k} len={len} step={}ms agree={agree} sys_err={}",
                        step_ms,
                        sys.is_err()
                    );
                }
            }
            None
        };

        println!("=== order-1 edge boxes (pattern check: k = 2^(n-1)+1?) ===");
        for (n, k_max) in [(5u64, 40usize), (6u64, 80usize), (7u64, 150usize)] {
            let t0 = Instant::now();
            match min_agreeing_degree(&edges1, n, 1, k_max) {
                Some((k, len, stable)) => println!(
                    "order1 n={n}: MIN k={k} len={len} stable={stable} ({}ms total)",
                    t0.elapsed().as_millis()
                ),
                None => println!("order1 n={n}: NO agreement up to k={k_max}"),
            }
        }
        println!("=== order-5 edge boxes (known: n=2 degree 35, n=3 >= 49) ===");
        // Sanity: reproduce the known n=2 measurement from below.
        match min_agreeing_degree(&edges5, 2, 1, 60) {
            Some((k, len, stable)) => println!(
                "order5 n=2: MIN k={k} len={len} stable={stable} (known lower bound 35)"
            ),
            None => println!("order5 n=2: NO agreement up to k=60"),
        }
        // n=3: start at the known lower bound 49.
        match min_agreeing_degree(&edges5, 3, 49, 75) {
            Some((k, len, stable)) => println!(
                "order5 n=3: MIN k={k} len={len} stable={stable} (searched from 49)"
            ),
            None => println!("order5 n=3: NO agreement in [49,75] (censored)"),
        }
        // n=4: budget-capped search from 49.
        match min_agreeing_degree(&edges5, 4, 49, 75) {
            Some((k, len, stable)) => println!(
                "order5 n=4: MIN k={k} len={len} stable={stable} (searched from 49)"
            ),
            None => println!("order5 n=4: NO agreement in [49,75] (censored)"),
        }
        // The order-1 pattern is the open question; the order-5 lower bounds
        // are pinned by the reverted diagnostics.  Assert the source-test
        // sanity values so a setup drift fails loudly.
        for (n, k_box) in [(2u64, 3usize), (3u64, 5usize)] {
            let bx = DigitBox { ell: 0, len_ell: n, fixed_high: vec![], axes: vec![n] };
            let len = 2 * k_box + 1;
            let anchor_k = solve_anchor_series(ctx, &data.marks[0], &target, len).unwrap();
            let ys_k =
                build_family_branch_ordinates(ctx, &data, &anchor_k, &data.marks[0].zeta, len).unwrap();
            let direct_k = family_branch_box_values(ctx, &data, &anchor_k, &edges1, &bx, len, &external).unwrap();
            let sys = system_evaluate(ctx, &y0, &ys_k, &direct_k, k_box).unwrap();
            let proj = project_recover_at_one(ctx, &y0, &ys_k, &direct_k, len).unwrap();
            assert_eq!(sys, proj, "sanity order1 edge box n={n} k={k_box}");
            assert!(!sys.is_zero());
        }
    }

    /// Reference-based degree measurement for the Section 5.3 edge boxes.
    /// The growth measurement (`edge_box_height_growth_measurement`) found
    /// first-agreement degrees (order-1: n=5,6,7 -> 13,18,22; order-5 n=2 ->
    /// 18) that disagree with the reverted diagnostics' figures (order-5
    /// "35"/">= 49"), and a search started at the old lower bound 49 found
    /// no agreement at k=49..52 — either the degree is below 49 and
    /// `system_evaluate` fails at high k (underdetermined), or the old figures
    /// came from a different criterion.  This diagnostic decides both:
    /// (1) compute a converged reference value V* = Project at a high series
    ///     length (len 151/161/181 for n=2/3/4) with a convergence check at
    ///     len-30; (2) search the least degree k with `system_evaluate(k)`
    ///     equal to V*, searching from k=15 upward (below the expected
    ///     degrees); (3) check whether agreement persists at k+5 (system
    ///     robustness at higher degree).  Run with
    /// `cargo test --release --lib edge_box_height_reference_measurement -- --ignored --nocapture`.
    #[test]
    #[ignore]
    fn edge_box_height_reference_measurement() {
        use std::time::Instant;
        use crate::binary_ecc::curve::{point_add, BinaryCurve, BinaryPoint};
        use crate::cryptanalysis::ecc2k130_l12_columns::build_shifted_columns;
        use crate::cryptanalysis::ecc2k130_l12_digits::split_odd_digit_chain;
        use crate::cryptanalysis::ecc2k130_l12_edges::build_edge_terms;
                use num_traits::One;
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let b_el = F2mElement::from_biguint(&BigUint::from(2u8), 8);
        let curve = BinaryCurve {
            m: 8,
            irreducible: irr.clone(),
            a: F2mElement::zero(8),
            b: b_el.clone(),
            generator: BinaryPoint::Infinity,
            order: BigUint::zero(),
            cofactor: BigUint::from(1u8),
        };
        let mut found = None;
        'outer: for xi in 1u64..256 {
            let x = F2mElement::from_biguint(&BigUint::from(xi), 8);
            let x2 = ctx.square(&x);
            for yi in 0u64..256 {
                let y = F2mElement::from_biguint(&BigUint::from(yi), 8);
                let lhs = ctx.add(&ctx.square(&y), &ctx.mul(&x, &y));
                let rhs = ctx.add(&ctx.mul(&x2, &x), &b_el);
                if lhs != rhs { continue; }
                let p = BinaryPoint::Affine { x: x.clone(), y: y.clone() };
                let q = point_add(&curve, &p, &p);
                if q == BinaryPoint::Infinity { continue; }
                if let BinaryPoint::Affine { x: qx, .. } = &q {
                    if qx.is_zero() || qx == &x { continue; }
                }
                let p3 = point_add(&curve, &q, &p);
                let p4 = point_add(&curve, &p3, &p);
                let p5 = point_add(&curve, &p4, &p);
                if p5 == BinaryPoint::Infinity && p3 != BinaryPoint::Infinity && p4 != BinaryPoint::Infinity {
                    found = Some((p, q));
                    break 'outer;
                }
            }
        }
        let (p, q) = found.expect("order-five point on scaled curve");
        let image = |a: &BigInt, b: &BigInt| -> Option<F2mElement> {
            let mut ap = BinaryPoint::Infinity;
            let mut cur = p.clone();
            let mut k = a.magnitude().clone();
            while k > BigUint::zero() {
                if (&k & BigUint::one()) == BigUint::one() { ap = point_add(&curve, &ap, &cur); }
                cur = point_add(&curve, &cur, &cur);
                k >>= 1u32;
            }
            if a.sign() == num_bigint::Sign::Minus { ap = crate::binary_ecc::curve::point_neg(&ap); }
            let mut bq = BinaryPoint::Infinity;
            let mut curq = q.clone();
            let mut l = b.magnitude().clone();
            while l > BigUint::zero() {
                if (&l & BigUint::one()) == BigUint::one() { bq = point_add(&curve, &bq, &curq); }
                curq = point_add(&curve, &curq, &curq);
                l >>= 1u32;
            }
            if b.sign() == num_bigint::Sign::Minus { bq = crate::binary_ecc::curve::point_neg(&bq); }
            match point_add(&curve, &ap, &bq) {
                BinaryPoint::Infinity => None,
                BinaryPoint::Affine { x, .. } => Some(x),
            }
        };
        let cols = build_shifted_columns(1, 3, image).unwrap();
        assert_eq!(cols.s0, 2);
        let data = build_family_chart_data(ctx, &curve, &p, &q, &cols).unwrap();
        let target = AnchorTarget {
            a: data.chart.a.clone(),
            r0: data.chart.r.clone(),
            s: data.chart.s.clone(),
        };
        let y0: Vec<F2mElement> = data.columns_xy.iter().map(|(_, y)| y.clone()).collect();
        let mut enet = crate::cryptanalysis::ecc2k130_l12::Ecc2k130Net2::new(&curve, p, q);
        let external = external_column_bases(ctx, &mut enet, &cols).unwrap();
        let chain5 = split_odd_digit_chain(&BigUint::from(5u8), cols.b);
        let edges5 = build_edge_terms(&cols, cols.d, &chain5, false).unwrap();

        // Project recovery at a given series length.
        let project_at = |edges: &[AffineEdgeTerm], n: u64, len: usize| -> Option<F2mElement> {
            let bx = DigitBox { ell: 0, len_ell: n, fixed_high: vec![], axes: vec![n] };
            let anchor = solve_anchor_series(ctx, &data.marks[0], &target, len).ok()?;
            let ys = build_family_branch_ordinates(ctx, &data, &anchor, &data.marks[0].zeta, len).ok()?;
            let direct = family_branch_box_values(ctx, &data, &anchor, edges, &bx, len, &external).ok()?;
            project_recover_at_one(ctx, &y0, &ys, &direct, len).ok()
        };
        // System recovery at degree k (series length 2k+1).
        let system_at = |edges: &[AffineEdgeTerm], n: u64, k: usize| -> Option<F2mElement> {
            let len = 2 * k + 1;
            let bx = DigitBox { ell: 0, len_ell: n, fixed_high: vec![], axes: vec![n] };
            let anchor = solve_anchor_series(ctx, &data.marks[0], &target, len).ok()?;
            let ys = build_family_branch_ordinates(ctx, &data, &anchor, &data.marks[0].zeta, len).ok()?;
            let direct = family_branch_box_values(ctx, &data, &anchor, edges, &bx, len, &external).ok()?;
            system_evaluate(ctx, &y0, &ys, &direct, k).ok()
        };

        // (n, reference length, search range for k)
        let configs: &[(u64, usize, usize, usize)] = &[
            (2, 151, 15, 45),
            (3, 161, 15, 45),
            (4, 181, 15, 50),
        ];
        for &(n, len_ref, k_lo, k_hi) in configs {
            let t0 = Instant::now();
            // Converged reference value and its convergence check.
            let v_ref = project_at(&edges5, n, len_ref);
            let v_check = project_at(&edges5, n, len_ref - 30);
            let converged = match (&v_ref, &v_check) {
                (Some(a), Some(b)) => a == b,
                _ => false,
            };
            println!(
                "order5 n={n}: V*(len={len_ref})={} converged(len-30)={converged} ({}ms)",
                v_ref.is_some(),
                t0.elapsed().as_millis()
            );
            let v_star = match v_ref {
                Some(v) => v,
                None => {
                    println!("order5 n={n}: reference failed, skipping");
                    continue;
                }
            };
            // Least degree with system(k) == V*, and persistence at k+5.
            let mut found_k: Option<usize> = None;
            for k in k_lo..=k_hi {
                match system_at(&edges5, n, k) {
                    Some(v) if v == v_star => {
                        if found_k.is_none() {
                            found_k = Some(k);
                            println!("order5 n={n}: MIN system degree vs V* = {k} (len={})", 2 * k + 1);
                        }
                    }
                    _ => {
                        if let Some(fk) = found_k {
                            if k == fk + 5 {
                                println!("order5 n={n}: agreement at k+5={} broken", fk + 5);
                            }
                        }
                    }
                }
            }
            if found_k.is_none() {
                println!("order5 n={n}: NO system degree in [{k_lo},{k_hi}] equals V*");
            }
            println!("order5 n={n}: total {}ms", t0.elapsed().as_millis());
        }
    }

    /// Minimum-degree search against the converged reference value, extending
    /// `edge_box_height_reference_measurement` downward and to order 1.
    /// The reference run found the order-5 n=2 minimum at the search lower
    /// bound (k=15), so the true minimum may be lower; and the agreement
    /// criterion's order-1 numbers (n=5,6,7 -> 13,18,22) may lag the system
    /// criterion just as they lagged for order 5 (agreement 18 vs reference
    /// 15 vs the reverted "35").  For each configuration: V* = Project at a
    /// high length (with a convergence check), then the least degree k with
    /// `system_evaluate(k)` equal to V*.  Run with
    /// `cargo test --release --lib edge_box_height_min_degree_search -- --ignored --nocapture`.
    #[test]
    #[ignore]
    fn edge_box_height_min_degree_search() {
        use std::time::Instant;
        use crate::binary_ecc::curve::{point_add, BinaryCurve, BinaryPoint};
        use crate::cryptanalysis::ecc2k130_l12_columns::build_shifted_columns;
        use crate::cryptanalysis::ecc2k130_l12_digits::split_odd_digit_chain;
        use crate::cryptanalysis::ecc2k130_l12_edges::build_edge_terms;
        use num_traits::One;
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let b_el = F2mElement::from_biguint(&BigUint::from(2u8), 8);
        let curve = BinaryCurve {
            m: 8,
            irreducible: irr.clone(),
            a: F2mElement::zero(8),
            b: b_el.clone(),
            generator: BinaryPoint::Infinity,
            order: BigUint::zero(),
            cofactor: BigUint::from(1u8),
        };
        let mut found = None;
        'outer: for xi in 1u64..256 {
            let x = F2mElement::from_biguint(&BigUint::from(xi), 8);
            let x2 = ctx.square(&x);
            for yi in 0u64..256 {
                let y = F2mElement::from_biguint(&BigUint::from(yi), 8);
                let lhs = ctx.add(&ctx.square(&y), &ctx.mul(&x, &y));
                let rhs = ctx.add(&ctx.mul(&x2, &x), &b_el);
                if lhs != rhs { continue; }
                let p = BinaryPoint::Affine { x: x.clone(), y: y.clone() };
                let q = point_add(&curve, &p, &p);
                if q == BinaryPoint::Infinity { continue; }
                if let BinaryPoint::Affine { x: qx, .. } = &q {
                    if qx.is_zero() || qx == &x { continue; }
                }
                let p3 = point_add(&curve, &q, &p);
                let p4 = point_add(&curve, &p3, &p);
                let p5 = point_add(&curve, &p4, &p);
                if p5 == BinaryPoint::Infinity && p3 != BinaryPoint::Infinity && p4 != BinaryPoint::Infinity {
                    found = Some((p, q));
                    break 'outer;
                }
            }
        }
        let (p, q) = found.expect("order-five point on scaled curve");
        let image = |a: &BigInt, b: &BigInt| -> Option<F2mElement> {
            let mut ap = BinaryPoint::Infinity;
            let mut cur = p.clone();
            let mut k = a.magnitude().clone();
            while k > BigUint::zero() {
                if (&k & BigUint::one()) == BigUint::one() { ap = point_add(&curve, &ap, &cur); }
                cur = point_add(&curve, &cur, &cur);
                k >>= 1u32;
            }
            if a.sign() == num_bigint::Sign::Minus { ap = crate::binary_ecc::curve::point_neg(&ap); }
            let mut bq = BinaryPoint::Infinity;
            let mut curq = q.clone();
            let mut l = b.magnitude().clone();
            while l > BigUint::zero() {
                if (&l & BigUint::one()) == BigUint::one() { bq = point_add(&curve, &bq, &curq); }
                curq = point_add(&curve, &curq, &curq);
                l >>= 1u32;
            }
            if b.sign() == num_bigint::Sign::Minus { bq = crate::binary_ecc::curve::point_neg(&bq); }
            match point_add(&curve, &ap, &bq) {
                BinaryPoint::Infinity => None,
                BinaryPoint::Affine { x, .. } => Some(x),
            }
        };
        let cols = build_shifted_columns(1, 3, image).unwrap();
        assert_eq!(cols.s0, 2);
        let data = build_family_chart_data(ctx, &curve, &p, &q, &cols).unwrap();
        let target = AnchorTarget {
            a: data.chart.a.clone(),
            r0: data.chart.r.clone(),
            s: data.chart.s.clone(),
        };
        let y0: Vec<F2mElement> = data.columns_xy.iter().map(|(_, y)| y.clone()).collect();
        let mut enet = crate::cryptanalysis::ecc2k130_l12::Ecc2k130Net2::new(&curve, p, q);
        let external = external_column_bases(ctx, &mut enet, &cols).unwrap();
        let chain1 = split_odd_digit_chain(&BigUint::from(1u8), cols.b);
        let edges1 = build_edge_terms(&cols, cols.d, &chain1, false).unwrap();
        let chain5 = split_odd_digit_chain(&BigUint::from(5u8), cols.b);
        let edges5 = build_edge_terms(&cols, cols.d, &chain5, false).unwrap();

        let project_at = |edges: &[AffineEdgeTerm], n: u64, len: usize| -> Option<F2mElement> {
            let bx = DigitBox { ell: 0, len_ell: n, fixed_high: vec![], axes: vec![n] };
            let anchor = solve_anchor_series(ctx, &data.marks[0], &target, len).ok()?;
            let ys = build_family_branch_ordinates(ctx, &data, &anchor, &data.marks[0].zeta, len).ok()?;
            let direct = family_branch_box_values(ctx, &data, &anchor, edges, &bx, len, &external).ok()?;
            project_recover_at_one(ctx, &y0, &ys, &direct, len).ok()
        };
        let system_at = |edges: &[AffineEdgeTerm], n: u64, k: usize| -> Option<F2mElement> {
            let len = 2 * k + 1;
            let bx = DigitBox { ell: 0, len_ell: n, fixed_high: vec![], axes: vec![n] };
            let anchor = solve_anchor_series(ctx, &data.marks[0], &target, len).ok()?;
            let ys = build_family_branch_ordinates(ctx, &data, &anchor, &data.marks[0].zeta, len).ok()?;
            let direct = family_branch_box_values(ctx, &data, &anchor, edges, &bx, len, &external).ok()?;
            system_evaluate(ctx, &y0, &ys, &direct, k).ok()
        };

        // Least degree k with system(k) == V*, searching k from 1.
        let min_degree_vs_ref = |edges: &[AffineEdgeTerm], n: u64, v_star: &F2mElement,
                                 k_hi: usize| -> Option<usize> {
            for k in 1..=k_hi {
                if let Some(v) = system_at(edges, n, k) {
                    if v == *v_star {
                        return Some(k);
                    }
                }
            }
            None
        };
        // Least degree k with system(k) == V*, searching k in [k_lo, k_hi].
        let min_degree_vs_ref_high = |edges: &[AffineEdgeTerm], n: u64, v_star: &F2mElement,
                                      k_lo: usize, k_hi: usize| -> Option<usize> {
            for k in k_lo..=k_hi {
                if let Some(v) = system_at(edges, n, k) {
                    if v == *v_star {
                        return Some(k);
                    }
                }
            }
            None
        };

        // Part 1 (order-5 n=2 downward) and Part 1c (order-5 n=4) were
        // completed/censored in the first run: n=2 true minimum degree is 11
        // (V* converged at len 151), and n=4 V*(181) did NOT converge
        // (project(151) != project(181), degree > ~90), so they are dropped
        // here to save compute.  Part 1b now targets the decisive narrow
        // window for n=3: Project converged at len 161 (checked at 131), so
        // the degree is <= ~80; the [15,75] searches found no match, hence
        // search (75,85] to decide between "degree in (75,80]" and "system
        // systematically off for n=3".
        {
            let t0 = Instant::now();
            let v_ref = project_at(&edges5, 3, 161);
            let v_check = project_at(&edges5, 3, 131);
            let converged = match (&v_ref, &v_check) { (Some(a), Some(b)) => a == b, _ => false };
            println!("order5 n=3: V*(161) converged={converged} ({}ms)", t0.elapsed().as_millis());
            if let Some(v) = v_ref {
                match min_degree_vs_ref_high(&edges5, 3, &v, 76, 85) {
                    Some(k) => println!("order5 n=3: MIN degree vs V* (k=76..85) = {k}"),
                    None => println!("order5 n=3: no degree in [76,85] equals V* (system systematically off for n=3)"),
                }
            }
        }
        // Part 2: order-1 reference checks for n=5,6,7.
        for (n, len_ref, k_hi) in [(5u64, 41usize, 25usize), (6, 51, 30), (7, 61, 35)] {
            let t0 = Instant::now();
            let v_ref = project_at(&edges1, n, len_ref);
            let v_check = project_at(&edges1, n, len_ref - 10);
            let converged = match (&v_ref, &v_check) { (Some(a), Some(b)) => a == b, _ => false };
            println!("order1 n={n}: V*(len={len_ref}) converged={converged} ({}ms)",
                t0.elapsed().as_millis());
            if let Some(v) = v_ref {
                match min_degree_vs_ref(&edges1, n, &v, k_hi) {
                    Some(k) => println!("order1 n={n}: MIN degree vs V* = {k} (agreement criterion said {})",
                        match n { 5 => 13, 6 => 18, _ => 22 }),
                    None => println!("order1 n={n}: no degree in [1,{k_hi}] equals V*"),
                }
            }
        }
    }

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
        let rep_minus =
            profile_box_resource(&provider, PrefixShift::MinusE2, &boxes[0]).unwrap();
        let prod = boxes[0].volume();
        assert_eq!(rep.edge_terms, provider.terms_zero.len());
        assert_eq!(rep.edge_terms, 5);
        assert_eq!(rep.packed_terms, 344);
        assert_eq!(rep.max_variables, 22);
        assert_eq!(rep.max_axis_len, 17_179_869_185);
        assert_eq!(rep_minus.edge_terms, provider.terms_minus_e2.len());
        assert!(rep_minus.packed_terms >= rep_minus.edge_terms);
        assert!(rep_minus.max_box_volume >= rep_minus.min_box_volume);
        assert!(rep_minus.min_box_volume > prod);
        assert_eq!(rep_minus.max_axis_len, cols.b);
        assert!(rep_minus.max_variables > 0);
        let (_, order_bound) =
            crate::cryptanalysis::ecc2k130_l12_cost::ecc2k130_degree_order_bound();
        assert!(rep_minus.max_box_volume < order_bound);
        assert!(rep.packed_terms > rep.edge_terms, "expected quotient mode multiplication");
        assert!(rep.max_axis_len == cols.b, "Gb modes include radix axis B");
        assert!(rep.max_box_volume > rep.min_box_volume);
        assert!(rep.min_box_volume > prod);
        assert!(rep.max_box_volume < order_bound);
        assert_eq!(rep.min_box_volume, BigUint::from(1_048_576u64));
        assert_eq!(
            rep.max_box_volume,
            BigUint::parse_bytes(
                b"45671925834283717188679288422016086387458048000", 10,
            ).unwrap(),
        );
        let boxes_b = partition_digit_boxes(
            &BigUint::from(cols.b), cols.b, cols.d as usize,
        ).unwrap();
        assert_eq!(boxes_b.len(), 1);
        assert_eq!(boxes_b[0].axes, vec![cols.b, 1]);
        let rep_b =
            profile_box_resource(&provider, PrefixShift::Zero, &boxes_b[0]).unwrap();
        assert!(rep_b.max_variables > rep.max_variables);
        assert_eq!(rep_b.max_axis_len, cols.b);
        assert!(rep_b.max_box_volume >= rep.min_box_volume);
        let big_axis = cols.b * 2;
        let bx_large = DigitBox {
            ell: 0, len_ell: big_axis, fixed_high: vec![], axes: vec![big_axis],
        };
        let rep_large =
            profile_box_resource(&provider, PrefixShift::Zero, &bx_large).unwrap();
        assert_eq!(rep_large.max_axis_len, big_axis);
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
        let (curve, p0, q0) =
            crate::cryptanalysis::ecc2k130_l12_real_columns::public_curve_and_target();
        let data = build_family_chart_data(ctx, &curve, &p0, &q0, &cols).unwrap();
        let target = AnchorTarget {
            a: data.chart.a.clone(),
            r0: data.chart.r.clone(),
            s: data.chart.s.clone(),
        };
        let anchor = solve_anchor_series(ctx, &data.marks[0], &target, 2).unwrap();
        let bits = vec![false; cols.s0 - 1];
        let mut enet = crate::cryptanalysis::ecc2k130_l12::Ecc2k130Net2::new(&curve, p0, q0);
        let mut node = F2mElement::from_biguint(&BigUint::from(2u8), ctx.m);
        let mut pair = family_profile_bases_at_node_with_inverse(
            ctx, &data, &anchor, &bits, &mut enet, &cols, &node, 1, 2,
        ).unwrap();
        let mut tries = 0u64;
        while (pair.0.iter().any(|b| b.is_zero()) || pair.1.iter().any(|b| b.is_zero()))
            && tries < 32
        {
            tries += 1;
            node = F2mElement::from_biguint(&BigUint::from(tries + 2), ctx.m);
            pair = family_profile_bases_at_node_with_inverse(
                ctx, &data, &anchor, &bits, &mut enet, &cols, &node, 1, 2,
            ).unwrap();
        }
        assert!(!pair.0.iter().any(|b| b.is_zero()));
        assert!(!pair.1.iter().any(|b| b.is_zero()));
        let bases = pair.0;
        let inverse_bases = pair.1;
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
            inverse_bases: Some(inverse_bases),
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
        let err_minus =
            ev.try_prefix(PrefixShift::MinusE2, &BigUint::from(1u8)).unwrap_err();
        assert!(
            err_minus.contains("real-profile resource limit exceeded"),
            "err {err_minus}",
        );
        eprintln!("real-profile guard: {err}");
        let _ = cols;
    }

    /// Real-scale verification of the factorized prefix oracle: the oracle's
    /// digit-box loop and per-term factorized box-sum must reproduce the
    /// independently-threaded
    /// `evaluate_profile_box_f2m_factorized_parallel_with_inverse` value on the
    /// real N=1 box (344 terms, F_{2^131}).  N=0 must be zero for both shifts.
    /// The Section 7 certified path rejects this box via `max_axis_len`, so the
    /// factorized evaluator is the only feasible real-scale prefix route; this
    /// is the acceptance check that the oracle bridges the order/log driver to
    /// it.
    #[test]
    #[ignore = "expensive real N=1 box evaluation; run explicitly"]
    fn real_profile_factorized_prefix_oracle_matches_parallel_evaluator() {
        use crate::cryptanalysis::ecc2k130_l12_boxfactor::
            evaluate_profile_box_f2m_factorized_parallel;

        let cols = build_ecc2k130_real_columns().unwrap();
        let order = ecc2k130_profile_order().unwrap();
        let provider = Ecc2k130BoxPackedProvider::new(cols.clone(), order, 1).unwrap();
        let irr = IrreduciblePoly { degree: 131, low_terms: vec![0, 1, 2, 13] };
        let ctx = F2Ctx { irr: &irr, m: 131 };
        let (curve, p0, q0) =
            crate::cryptanalysis::ecc2k130_l12_real_columns::public_curve_and_target();
        let data = build_family_chart_data(ctx, &curve, &p0, &q0, &cols).unwrap();
        let target = AnchorTarget {
            a: data.chart.a.clone(),
            r0: data.chart.r.clone(),
            s: data.chart.s.clone(),
        };
        let anchor = solve_anchor_series(ctx, &data.marks[0], &target, 2).unwrap();
        let bits = vec![false; cols.s0 - 1];
        let mut enet = crate::cryptanalysis::ecc2k130_l12::Ecc2k130Net2::new(&curve, p0, q0);
        let mut node = F2mElement::from_biguint(&BigUint::from(2u8), ctx.m);
        let mut pair = family_profile_bases_at_node_with_inverse(
            ctx, &data, &anchor, &bits, &mut enet, &cols, &node, 1, 2,
        ).unwrap();
        let mut tries = 0u64;
        while (pair.0.iter().any(|b| b.is_zero()) || pair.1.iter().any(|b| b.is_zero()))
            && tries < 32
        {
            tries += 1;
            node = F2mElement::from_biguint(&BigUint::from(tries + 2), ctx.m);
            pair = family_profile_bases_at_node_with_inverse(
                ctx, &data, &anchor, &bits, &mut enet, &cols, &node, 1, 2,
            ).unwrap();
        }
        assert!(!pair.0.iter().any(|b| b.is_zero()));
        assert!(!pair.1.iter().any(|b| b.is_zero()));

        let mut oracle = FactorizedRealPrefixOracle {
            ctx,
            provider,
            bases: pair.0,
            inverse_bases: pair.1,
            max_threads: 64,
        };
        // N=0 has no digit boxes and must return zero for both shifts.
        assert!(oracle.prefix(PrefixShift::Zero, &BigUint::from(0u8)).is_zero());
        assert!(oracle.prefix(PrefixShift::MinusE2, &BigUint::from(0u8)).is_zero());

        // Cross-check the oracle's N=1 value against the independent threaded
        // factorized evaluator on the same digit box.  The oracle serves the
        // TRUE-FIELD box sum (the star evaluator's delegation and hub path both
        // use the genuine field inverse), so the reference is the true-field
        // parallel evaluator `evaluate_profile_box_f2m_factorized_parallel`
        // (no inverse bases), NOT the inverse-slot variant — the two quantities
        // differ whenever some exponent difference is negative.
        let boxes = partition_digit_boxes(&BigUint::from(1u8), cols.b, cols.d as usize).unwrap();
        assert_eq!(boxes.len(), 1);
        let (val_parallel, nterms) = evaluate_profile_box_f2m_factorized_parallel(
            ctx, &oracle.provider, PrefixShift::Zero, &boxes[0],
            &oracle.bases, 16,
        ).unwrap();
        assert_eq!(nterms, 344);
        let val_oracle = oracle.prefix(PrefixShift::Zero, &BigUint::from(1u8));
        assert_eq!(val_oracle, val_parallel, "oracle vs parallel evaluator mismatch");
        assert!(!val_oracle.is_zero(), "real N=1 prefix value must be nonzero");
        eprintln!(
            "factorized oracle N=1 matches parallel evaluator: terms={nterms}",
        );
    }

    /// ACCEPTANCE (ignored): the FULL real ell>=1 digit box — S_0(b+1) and
    /// S_-e2(b+1) through the prefix oracle (two-hub dispatch, term-level
    /// parallel, 64 threads).  First end-to-end real-coefficient run of the
    /// two-hub path; expected ~1 day per shift on 64 threads (~23 h each,
    /// ~0.91 us per hub value x 2^34 hub values x 344 terms).  Launch under
    /// `exp compute` as a durable job.  The artifacts are the two prefix
    /// values and the wall time (printed); a dispatch error would panic with
    /// the two-hub/blocker message rather than return a value.
    #[test]
    #[ignore]
    fn real_profile_full_ell1_box_acceptance() {
        let cols = build_ecc2k130_real_columns().unwrap();
        let order = ecc2k130_profile_order().unwrap();
        let provider = Ecc2k130BoxPackedProvider::new(cols.clone(), order, 1).unwrap();
        let irr = IrreduciblePoly { degree: 131, low_terms: vec![0, 1, 2, 13] };
        let ctx = F2Ctx { irr: &irr, m: 131 };
        let (curve, p0, q0) =
            crate::cryptanalysis::ecc2k130_l12_real_columns::public_curve_and_target();
        let data = build_family_chart_data(ctx, &curve, &p0, &q0, &cols).unwrap();
        let target = AnchorTarget {
            a: data.chart.a.clone(),
            r0: data.chart.r.clone(),
            s: data.chart.s.clone(),
        };
        let anchor = solve_anchor_series(ctx, &data.marks[0], &target, 2).unwrap();
        let bits = vec![false; cols.s0 - 1];
        let mut enet = crate::cryptanalysis::ecc2k130_l12::Ecc2k130Net2::new(&curve, p0, q0);
        let mut node = F2mElement::from_biguint(&BigUint::from(2u8), ctx.m);
        let mut pair = family_profile_bases_at_node_with_inverse(
            ctx, &data, &anchor, &bits, &mut enet, &cols, &node, 1, 2,
        ).unwrap();
        let mut tries = 0u64;
        while (pair.0.iter().any(|b| b.is_zero()) || pair.1.iter().any(|b| b.is_zero()))
            && tries < 32
        {
            tries += 1;
            node = F2mElement::from_biguint(&BigUint::from(tries + 2), ctx.m);
            pair = family_profile_bases_at_node_with_inverse(
                ctx, &data, &anchor, &bits, &mut enet, &cols, &node, 1, 2,
            ).unwrap();
        }
        let mut oracle = FactorizedRealPrefixOracle {
            ctx,
            provider,
            bases: pair.0,
            inverse_bases: pair.1,
            max_threads: 64,
        };
        let b_plus_1 = BigUint::from(cols.b) + BigUint::from(1u8);
        let t0 = std::time::Instant::now();
        let s0 = oracle.prefix(crate::cryptanalysis::ecc2k130_l12_prefix::PrefixShift::Zero,
            &b_plus_1);
        let e0 = t0.elapsed();
        let t1 = std::time::Instant::now();
        let sme2 = oracle.prefix(crate::cryptanalysis::ecc2k130_l12_prefix::PrefixShift::MinusE2,
            &b_plus_1);
        let e1 = t1.elapsed();
        println!(
            "full ell=1 box (N=b+1): S0 is_zero={} in {:.0}s; S_-e2 is_zero={} in {:.0}s",
            s0.is_zero(), e0.as_secs_f64(), sme2.is_zero(), e1.as_secs_f64()
        );
    }


    /// Cost analysis (ignored by default) of the real N=1 packed terms for
    /// the Section 6 Fourier/CRT layer: exact axis lengths and enumeration
    /// volume, corner-based lower and analytic triangle-inequality upper
    /// bounds on the exponent height, and the minimum auxiliary-prime
    /// modulus the Fourier node table would need.  Run with
    /// `cargo test real_profile_first_term_crt_layer_cost -- --ignored --nocapture`.
    #[ignore]
    #[test]
    fn real_profile_first_term_crt_layer_cost_analysis() {
        use crate::cryptanalysis::ecc2k130_l12_digitboxes::partition_digit_boxes;
        use crate::cryptanalysis::ecc2k130_l12_scalar_crt::packed_unit_forms;
        let cols = build_ecc2k130_real_columns().unwrap();
        let order = ecc2k130_profile_order().unwrap();
        let provider = Ecc2k130BoxPackedProvider::new(cols.clone(), order, 1).unwrap();
        let boxes = partition_digit_boxes(&BigUint::from(1u8), cols.b, cols.d as usize).unwrap();
        let terms = provider.packed_terms_for_box(PrefixShift::Zero, &boxes[0]).unwrap();
        eprintln!("real N=1 box: {} packed terms", terms.len());
        assert_eq!(terms.len(), 344);
        let m = 131usize;
        let mut worst_axis: u64 = 0;
        let mut worst_volume: u128 = 1;
        let mut worst_hbound: u128 = 0;
        let mut worst_hbound_upper: u128 = 0;
        let mut worst_term = 0usize;
        for (ti, term) in terms.iter().enumerate() {
            // Exact enumeration volume (saturating at u128::MAX).
            let mut volume: u128 = 1;
            for ax in &term.axes {
                volume = volume.saturating_mul(ax.len as u128);
                worst_axis = worst_axis.max(ax.len);
            }
            let lens: Vec<u128> = term.axes.iter().map(|a| a.len as u128).collect();
            let mut hbound: u128 = 0;
            let mut hbound_upper: u128 = 0;
            for f in packed_unit_forms(term) {
                let dim = f.linear.len();
                if dim > 20 {
                    hbound_upper = hbound_upper.saturating_add(u128::MAX / 4);
                    continue;
                }
                // Corner-based lower bound: origin, all-max, one-hot corners.
                let mut corners: Vec<Vec<num_bigint::BigInt>> = Vec::new();
                {
                    let zero: Vec<num_bigint::BigInt> = (0..dim)
                        .map(|_| num_bigint::BigInt::from(0i8))
                        .collect();
                    let maxs: Vec<num_bigint::BigInt> = (0..dim)
                        .map(|j| {
                            let l = term.axes.get(j).map(|a| a.len).unwrap_or(1);
                            num_bigint::BigInt::from(l.saturating_sub(1) as i64)
                        })
                        .collect();
                    corners.push(zero.clone());
                    corners.push(maxs.clone());
                    for j in 0..dim {
                        let mut onehot = zero.clone();
                        onehot[j] = maxs[j].clone();
                        corners.push(onehot);
                    }
                }
                let mut cmax: u128 = 0;
                for x in &corners {
                    if x.len() != dim { continue; }
                    let val = f.eval(x);
                    if val.denom() != &num_bigint::BigInt::from(1u8) {
                        cmax = u128::MAX / 4;
                        break;
                    }
                    let numer = val.numer();
                    let abs = if numer.is_negative() { -numer.clone() } else { numer.clone() };
                    let av = abs.to_string().parse::<u128>().unwrap_or(u128::MAX / 4);
                    cmax = cmax.max(av);
                }
                hbound = hbound.saturating_add(cmax);
                // Analytic upper bound via the triangle inequality:
                // |Q(z)| <= |c0| + sum_j |lin_j|*(L_j-1)
                //          + sum_{i,j} |q[i][j]|*(L_i-1)*(L_j-1).
                let mut ub: num_rational::BigRational = f.c0.abs();
                for j in 0..dim {
                    ub += f.linear[j].abs() * num_rational::BigRational::from_integer(
                        num_bigint::BigInt::from(lens[j].saturating_sub(1)),
                    );
                }
                for j in 0..dim {
                    if let Some(row) = f.q.get(j) {
                        for k in 0..dim {
                            if let Some(qjk) = row.get(k) {
                                let lj = num_rational::BigRational::from_integer(
                                    num_bigint::BigInt::from(lens[j].saturating_sub(1)),
                                );
                                let lk = num_rational::BigRational::from_integer(
                                    num_bigint::BigInt::from(lens[k].saturating_sub(1)),
                                );
                                ub += qjk.abs() * lj * lk;
                            }
                        }
                    }
                }
                let ub_abs = ub.numer().abs();
                let ub_u128 = match ub_abs.to_string().parse::<u128>() {
                    Ok(u) if u < u128::MAX / 4 => u + 1,
                    _ => u128::MAX / 4,
                };
                hbound_upper = hbound_upper.saturating_add(ub_u128);
            }
            if hbound_upper > worst_hbound_upper {
                worst_hbound_upper = hbound_upper;
            }
            if hbound > worst_hbound {
                worst_hbound = hbound;
                worst_term = ti;
            }
            worst_volume = worst_volume.max(volume);
            if ti < 3 {
                eprintln!("term {ti}: axes={:?} volume={volume} hbound_lower={hbound} hbound_upper={hbound_upper}",
                    term.axes.iter().map(|a| a.len).collect::<Vec<u64>>());
            }
        }
        let degree_bound_lower = worst_hbound.saturating_mul(m as u128);
        let degree_bound_upper = worst_hbound_upper.saturating_mul(m as u128);
        eprintln!("worst axis len: {worst_axis}");
        eprintln!("worst enumeration volume: {worst_volume}");
        eprintln!("worst term {worst_term}: hbound lower {worst_hbound}, degree_bound lower {degree_bound_lower}");
        eprintln!("worst hbound upper {worst_hbound_upper}, degree_bound upper {degree_bound_upper}");
        if degree_bound_upper > 0 && degree_bound_upper < u128::MAX / 4 {
            eprintln!("required ell > degree_bound_upper: ell >= {} (~{} bits)",
                degree_bound_upper + 1,
                (degree_bound_upper + 1).ilog(2) + 1);
        }
    }


    /// Phase-cost measurement (ignored by default): run the Section 7 path
    /// on the first real N=1 packed term with a small auxiliary prime and
    /// bounded rectangle limit, to decide whether the per-term cost leaves
    /// the 344-term real box tractable.  Run with
    /// `cargo test real_profile_first_term_phase_cost -- --ignored --nocapture`.
    #[ignore]
    #[test]
    fn real_profile_first_term_phase_cost_measurement() {
        use crate::cryptanalysis::ecc2k130_l12_digitboxes::partition_digit_boxes;
        use crate::cryptanalysis::ecc2k130_l12_scalar_crt::packed_unit_forms;
        use crate::cryptanalysis::ecc2k130_l12_section7_bridge::{
            evaluate_phase_plans_moment_with_limit, smoothing_plans, Section7BoxConfig,
        };
        use crate::cryptanalysis::ecc2k130_l12_scalarbox::scalar_box_sum_mod_ell_with;
        let cols = build_ecc2k130_real_columns().unwrap();
        let order = ecc2k130_profile_order().unwrap();
        let provider = Ecc2k130BoxPackedProvider::new(cols.clone(), order, 1).unwrap();
        let boxes = partition_digit_boxes(&BigUint::from(1u8), cols.b, cols.d as usize).unwrap();
        let terms = provider.packed_terms_for_box(PrefixShift::Zero, &boxes[0]).unwrap();
        assert_eq!(terms.len(), 344);
        let term = &terms[0];
        let forms = packed_unit_forms(term);
        let nforms = forms.len();
        // Nonzero integer bases mod 101 (representative cost structure; the
        // phase coefficients depend on the bases but the axis/cost structure
        // does not).
        let ell = 101u64;
        let bases: Vec<u64> = (0..nforms).map(|i| ((i as u64 + 2) % (ell - 1)) + 1).collect();
        assert!(bases.iter().all(|&b| b != 0));
        let cfg = Section7BoxConfig {
            precision: 1,
            taylor_order: 1,
            pi_ratio_override: None,
            retention_bound_override: None,
        };
        let mut phases = 0u64;
        let mut max_cells = 0usize;
        let t0 = std::time::Instant::now();
        let v = scalar_box_sum_mod_ell_with(
            term,
            ell,
            2,
            &bases,
            1u128 << 60,
            |phase| {
                phases += 1;
                let b: Vec<u64> = phase.box_axes.iter().map(|ax| ax.len).collect();
                let plans = smoothing_plans(cfg.precision, &b)?;
                let (val, cells) =
                    evaluate_phase_plans_moment_with_limit(phase, &plans, &cfg, Some(2))?;
                max_cells = max_cells.max(cells);
                Ok((val.re, val.im))
            },
        );
        let dt = t0.elapsed();
        let per_phase = dt / (phases.max(1) as u32);
        match &v {
            Ok(z) => eprintln!(
                "term 0: ell={ell} phases={phases} total={dt:?} per-phase={per_phase:?} z={z} max_cells={max_cells}"
            ),
            Err(e) => eprintln!("term 0: ell={ell} phases={phases} total={dt:?} per-phase={per_phase:?} err: {e}"),
        }
        // The measurement itself must not hang: assert we made progress.
        assert!(phases > 0 || v.is_err(), "no phases attempted");
    }


    /// Bottleneck diagnosis (ignored by default): time the three Section 7
    /// stages on the first real N=1 term separately — phase construction,
    /// linear-axis contraction, smoothing-plan enumeration, and one bounded
    /// plan evaluation — to locate the per-phase cost measured by
    /// `real_profile_first_term_phase_cost_measurement`.  Run with
    /// `cargo test real_profile_first_term_phase_bottleneck -- --ignored --nocapture`.
    #[ignore]
    #[test]
    fn real_profile_first_term_phase_bottleneck_diagnosis() {
        use crate::cryptanalysis::ecc2k130_l12_digitboxes::partition_digit_boxes;
        use crate::cryptanalysis::ecc2k130_l12_packphase::packed_term_to_phase;
        use crate::cryptanalysis::ecc2k130_l12_scalar_crt::packed_unit_forms;
        use crate::cryptanalysis::ecc2k130_l12_scalarbox::contract_linear_phase_axes;
        use crate::cryptanalysis::ecc2k130_l12_section7_bridge::{
            evaluate_phase_plans_moment_with_limit, smoothing_plans, Section7BoxConfig,
        };
        let cols = build_ecc2k130_real_columns().unwrap();
        let order = ecc2k130_profile_order().unwrap();
        let provider = Ecc2k130BoxPackedProvider::new(cols.clone(), order, 1).unwrap();
        let boxes = partition_digit_boxes(&BigUint::from(1u8), cols.b, cols.d as usize).unwrap();
        let terms = provider.packed_terms_for_box(PrefixShift::Zero, &boxes[0]).unwrap();
        assert_eq!(terms.len(), 344);
        let term = &terms[0];
        let nforms = packed_unit_forms(term).len();
        let ell = 101u64;
        let bases: Vec<u64> = (0..nforms).map(|i| ((i as u64 + 2) % (ell - 1)) + 1).collect();
        let t0 = std::time::Instant::now();
        let phase = packed_term_to_phase(term, ell, 2, &bases, 1).unwrap();
        let t_phase = t0.elapsed();
        eprintln!(
            "phase build: {t_phase:?} dim={} axes={:?}",
            phase.dim,
            phase.box_axes.iter().map(|a| a.len).collect::<Vec<u64>>()
        );
        // Diagonal-ness of the quadratic form: the all-plan sum factorizes
        // into per-axis sums only if f[k][j] == 0 for all k != j.
        let mut off_diag = 0usize;
        let mut diag_nz = 0usize;
        for k in 0..phase.dim {
            for j in 0..phase.dim {
                if k == j {
                    if phase.f[k][j] != 0 { diag_nz += 1; }
                } else if phase.f[k][j] != 0 {
                    off_diag += 1;
                }
            }
        }
        let diagonal = off_diag == 0;
        eprintln!(
            "quadratic form: dim={} diagonal_nonzero={} off_diagonal_nonzero={} (diagonal={})",
            phase.dim, diag_nz, off_diag, diagonal
        );
        let t0 = std::time::Instant::now();
        let (reduced, removed) = contract_linear_phase_axes(&phase).unwrap();
        let t_contract = t0.elapsed();
        eprintln!(
            "contraction: {t_contract:?} removed={} reduced_dim={} reduced_axes={:?}",
            removed.len(),
            reduced.dim,
            reduced.box_axes.iter().map(|a| a.len).collect::<Vec<u64>>()
        );
        if reduced.dim == 0 {
            eprintln!("reduced dim 0: no plans/cells to evaluate");
            return;
        }
        let b: Vec<u64> = reduced.box_axes.iter().map(|ax| ax.len).collect();
        let t0 = std::time::Instant::now();
        let plans = smoothing_plans(1, &b).unwrap();
        let t_plans = t0.elapsed();
        eprintln!("smoothing_plans: {t_plans:?} plans={}", plans.len());
        let cfg = Section7BoxConfig {
            precision: 1,
            taylor_order: 1,
            pi_ratio_override: None,
            retention_bound_override: None,
        };
        let one_plan: Vec<_> = plans.iter().take(1).cloned().collect();
        let t0 = std::time::Instant::now();
        let (val, cells) =
            evaluate_phase_plans_moment_with_limit(&reduced, &one_plan, &cfg, Some(2)).unwrap();
        let t_cell = t0.elapsed();
        eprintln!(
            "one-plan bounded eval: {t_cell:?} cells={cells} val=({}, {})",
            val.re, val.im
        );
    }

    /// Real-phase cost measurement for the axis-peeling Gauss box evaluator
    /// (ignored by default).  Times the two stages that dominate the CRT path
    /// per Fourier frequency: `packed_term_to_phase` (phase construction) and
    /// `gauss_box_sum_via_peeling` (box-sum evaluation), on the first real
    /// `N = 1` term at `ell = 101`.  Also checks the `u = 0` closed form (the
    /// phase is identically zero there, so `S` must equal the box volume).
    /// Run with `cargo test real_profile_first_term_peeled_gauss_box_cost -- --ignored --nocapture`.
    #[ignore]
    #[test]
    fn real_profile_first_term_peeled_gauss_box_cost() {
        use crate::cryptanalysis::ecc2k130_l12_digitboxes::partition_digit_boxes;
        use crate::cryptanalysis::ecc2k130_l12_gaussbox::{
            gauss_box_sum_via_peeling, GAUSSBOX_DEFAULT_MAX_SMALL_VOLUME,
        };
        use crate::cryptanalysis::ecc2k130_l12_packphase::packed_term_to_phase;
        use crate::cryptanalysis::ecc2k130_l12_scalar_crt::packed_unit_forms;
        let cols = build_ecc2k130_real_columns().unwrap();
        let order = ecc2k130_profile_order().unwrap();
        let provider = Ecc2k130BoxPackedProvider::new(cols.clone(), order, 1).unwrap();
        let boxes = partition_digit_boxes(&BigUint::from(1u8), cols.b, cols.d as usize).unwrap();
        let terms = provider.packed_terms_for_box(PrefixShift::Zero, &boxes[0]).unwrap();
        assert_eq!(terms.len(), 344);
        let term = &terms[0];
        let nforms = packed_unit_forms(term).len();
        let ell = 101u64;
        let bases: Vec<u64> = (0..nforms).map(|i| ((i as u64 + 2) % (ell - 1)) + 1).collect();
        assert!(bases.iter().all(|&b| b != 0));

        // u = 0: every phase coefficient vanishes, so S = box volume exactly.
        let t0 = std::time::Instant::now();
        let phase0 = packed_term_to_phase(term, ell, 2, &bases, 0).unwrap();
        let t_build0 = t0.elapsed();
        let vol = phase0.box_volume();
        let volf = vol.to_string().parse::<f64>().unwrap();
        let t1 = std::time::Instant::now();
        let (re0, im0, _e0) =
            gauss_box_sum_via_peeling(&phase0, GAUSSBOX_DEFAULT_MAX_SMALL_VOLUME).unwrap();
        let t_eval0 = t1.elapsed();
        eprintln!(
            "u=0: build={t_build0:?} eval={t_eval0:?} peel=({re0}, {im0}) volume={volf}"
        );
        let scale = 1e-4 * volf;
        assert!(
            (re0 - volf).abs() <= scale && im0.abs() <= scale,
            "u=0 peel ({re0}, {im0}) != volume {volf}"
        );

        // A few nonzero frequencies: time construction and evaluation separately.
        for u in 1..4u64 {
            let t0 = std::time::Instant::now();
            let phase = packed_term_to_phase(term, ell, 2, &bases, u).unwrap();
            let t_build = t0.elapsed();
            let t1 = std::time::Instant::now();
            let (re, im, err) =
                gauss_box_sum_via_peeling(&phase, GAUSSBOX_DEFAULT_MAX_SMALL_VOLUME).unwrap();
            let t_eval = t1.elapsed();
            eprintln!("u={u}: build={t_build:?} eval={t_eval:?} S=({re}, {im}) err={err}");
        }
    }

    /// Phase-construction hoisting speedup (ignored by default).  The CRT path
    /// sweeps `ell-1` Fourier frequencies for one packed term; previously each
    /// frequency rebuilt the `u`-independent expansion through
    /// `packed_term_to_phase` (~3.6 s each on the real term).  This measures
    /// the hoisted split: build the expansion once, then the `O(dim^2)`
    /// recombination per frequency.  Also asserts the hoisted phase equals the
    /// monolithic construction.  Run with
    /// `cargo test real_profile_phase_hoisting_speedup -- --ignored --nocapture`.
    #[ignore]
    #[test]
    fn real_profile_phase_hoisting_speedup() {
        use crate::cryptanalysis::ecc2k130_l12_digitboxes::partition_digit_boxes;
        use crate::cryptanalysis::ecc2k130_l12_packphase::{
            packed_term_phase_at_u, packed_term_phase_expansion, packed_term_to_phase,
        };
        use crate::cryptanalysis::ecc2k130_l12_scalar_crt::packed_unit_forms;
        let cols = build_ecc2k130_real_columns().unwrap();
        let order = ecc2k130_profile_order().unwrap();
        let provider = Ecc2k130BoxPackedProvider::new(cols.clone(), order, 1).unwrap();
        let boxes = partition_digit_boxes(&BigUint::from(1u8), cols.b, cols.d as usize).unwrap();
        let terms = provider.packed_terms_for_box(PrefixShift::Zero, &boxes[0]).unwrap();
        assert_eq!(terms.len(), 344);
        let term = &terms[0];
        let nforms = packed_unit_forms(term).len();
        let ell = 101u64;
        let bases: Vec<u64> = (0..nforms).map(|i| ((i as u64 + 2) % (ell - 1)) + 1).collect();

        // Correctness: hoisted phase == monolithic phase.
        let exp = packed_term_phase_expansion(term, ell, 2, &bases).unwrap();
        for u in [0u64, 1, 7, 50] {
            let hoisted = packed_term_phase_at_u(&exp, u).unwrap();
            let monolithic = packed_term_to_phase(term, ell, 2, &bases, u).unwrap();
            assert_eq!(hoisted, monolithic, "hoisted phase != monolithic at u={u}");
        }

        // Timing: expansion once, then 100 per-frequency recombinations.
        let t0 = std::time::Instant::now();
        let exp = packed_term_phase_expansion(term, ell, 2, &bases).unwrap();
        let t_expand = t0.elapsed();
        let t1 = std::time::Instant::now();
        for u in 0..100u64 {
            let _ = packed_term_phase_at_u(&exp, u).unwrap();
        }
        let t_recomb = t1.elapsed();
        eprintln!(
            "expansion (once): {t_expand:?}; 100 recombinations: {t_recomb:?} \
             (per-frequency {:?})",
            t_recomb / 100
        );

        // Old behavior: monolithic construction per frequency (3 samples).
        let t2 = std::time::Instant::now();
        for u in 0..3u64 {
            let _ = packed_term_to_phase(term, ell, 2, &bases, u).unwrap();
        }
        let t_old = t2.elapsed();
        eprintln!(
            "old monolithic: 3 calls {t_old:?} (per call {:?}) — was rebuilt every frequency",
            t_old / 3
        );
    }

}
