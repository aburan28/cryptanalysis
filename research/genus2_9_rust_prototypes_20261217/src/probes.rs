//! Twenty-four executable toy screens for the lead cards in the companion
//! report. These screens do not produce discrete logarithms or attack costs.

use std::collections::BTreeSet;

use crate::{
    cover::CubicCover,
    field::{Fp, QuadraticElement},
    plane::{arithmetic_genus, node_fixture, split_quadric_ruling_cubic, PlaneCurve, Point},
    polynomial::Poly,
    relations::{
        choose_cold, classify_large_primes, fold_rows, graph_cycle_count, incidence_two_core, rank,
        ColdCost,
    },
};

pub const IDS: [&str; 24] = [
    "G2-M", "G2-R", "G2-C", "G3-M", "G3-R", "G3-C", "G4-M", "G4-R", "G4-C", "G5-M", "G5-R", "G5-C",
    "G6-M", "G6-R", "G6-C", "G7-M", "G7-R", "G7-C", "G8-M", "G8-R", "G8-C", "G9-M", "G9-R", "G9-C",
];

const CLASS_BLOCKER: &str =
    "Requires a certified subgroup and replayed Picard/Jacobian relation identities.";
const NODAL_BLOCKER: &str = "Rational-node scan is not a normalization, irreducibility, or geometric-genus certificate; no Picard relation is constructed.";
const COST_BLOCKER: &str =
    "Toy operation counts are not matched cold attack timings or a DLP solve.";

#[derive(Clone, Debug)]
pub struct ProbeResult {
    pub id: &'static str,
    pub diagnostic: String,
    pub blocker: &'static str,
}

fn result(id: &'static str, diagnostic: impl Into<String>, blocker: &'static str) -> ProbeResult {
    ProbeResult {
        id,
        diagnostic: diagnostic.into(),
        blocker,
    }
}

fn poly_add(a: &Poly, b: &Poly, f: Fp) -> Poly {
    let mut c = vec![0; a.coeffs.len().max(b.coeffs.len())];
    for (i, &v) in a.coeffs.iter().enumerate() {
        c[i] = f.add(c[i], v);
    }
    for (i, &v) in b.coeffs.iter().enumerate() {
        c[i] = f.add(c[i], v);
    }
    Poly::new(f, c)
}

fn signed_support() -> Result<String, String> {
    let f = Fp::new(11)?;
    let u = Poly::new(f, vec![2, 8, 1]); // (x-1)(x-2)
    let v = Poly::new(f, vec![1, 1]);
    let square = v.mul(&v, f);
    let mut squarefree = None;
    for c in 0..f.order() {
        let h = Poly::new(f, vec![c, 0, 0, 1]);
        let rhs = poly_add(&square, &u.mul(&h, f), f);
        if rhs.gcd(&rhs.derivative(f), f)?.degree() == Some(0) {
            squarefree = Some(rhs);
            break;
        }
    }
    let rhs = squarefree.ok_or("genus-two fixture search exhausted")?;
    let neg_v = Poly::new(f, v.coeffs.iter().map(|&c| f.sub(0, c)).collect());
    for signed_v in [&v, &neg_v] {
        let signed_square = signed_v.mul(signed_v, f);
        let difference = Poly::new(
            f,
            signed_square
                .coeffs
                .iter()
                .enumerate()
                .map(|(i, &c)| f.sub(c, rhs.coeffs.get(i).copied().unwrap_or(0)))
                .chain(
                    (signed_square.coeffs.len()..rhs.coeffs.len()).map(|i| f.sub(0, rhs.coeffs[i])),
                )
                .collect(),
        );
        if difference.div_rem(&u, f)?.1.degree().is_some() {
            return Err("signed Mumford fixture is invalid".into());
        }
    }
    let (smooth, divisions) = u.staged_smooth(1, f)?;
    Ok(format!("squarefree degree-5 model; both signs satisfy v^2=f mod u; deg(u)=2; 1-smooth={smooth}; trial divisions={divisions}"))
}

fn lp_pool(id: &'static str, two: bool) -> Result<ProbeResult, String> {
    let f = Fp::new(5)?;
    let quadratic = Poly::new(f, vec![2, 0, 1]);
    let mut residual = quadratic.clone();
    if two {
        residual = residual.mul(&Poly::new(f, vec![3, 0, 1]), f);
    }
    let profile = residual.factor_degrees(f)?.degrees;
    let class = classify_large_primes(&profile, 1, 2, if two { 2 } else { 1 });
    let edges = if two {
        vec![(1, 2), (2, 3), (1, 3)]
    } else {
        vec![(0, 1), (0, 1)]
    };
    let cycles = graph_cycle_count(&edges, 4)?;
    Ok(result(id, format!("factor degrees={profile:?}; class={class:?}; partial graph edges={}; graph nullity={cycles}", edges.len()), CLASS_BLOCKER))
}

fn fold_probe(id: &'static str, cubic: bool, rank_target: bool) -> Result<ProbeResult, String> {
    let (f, permutation, scalar, rows) = if cubic {
        (
            Fp::new(13)?,
            vec![1, 2, 0, 4, 5, 3],
            3,
            vec![
                vec![1, 0, 0, 0, 0, 0],
                vec![0, 1, 0, 0, 0, 0],
                vec![0, 0, 1, 0, 0, 0],
                vec![0, 0, 0, 1, 0, 0],
                vec![0, 0, 0, 0, 1, 0],
                vec![0, 0, 0, 0, 0, 1],
            ],
        )
    } else {
        (
            Fp::new(11)?,
            vec![1, 0, 3, 2],
            10,
            vec![
                vec![1, 0, 0, 0],
                vec![0, 1, 0, 0],
                vec![0, 0, 1, 0],
                vec![0, 0, 0, 1],
            ],
        )
    };
    let declined = fold_rows(&rows, &permutation, None, f).is_err();
    let folded = fold_rows(&rows, &permutation, Some(scalar), f)?;
    let target = folded.orbit_sizes.len();
    let first_rank = rank(&folded.rows[..target.saturating_sub(1)], f)?;
    let reached = if rank_target {
        first_rank < target && folded.folded_rank >= target
    } else {
        folded.folded_rank >= target
    };
    Ok(result(id, format!("columns {}→{}; formal ranks {}→{}; scalar-missing control declined={declined}; rank target {target} reached={reached}",
        permutation.len(), target, folded.original_rank, folded.folded_rank),
        "Synthetic scalar action is internally consistent, but no curve/subgroup scalar action or transformed divisor relation has been certified."))
}

fn quartic_batch() -> Result<String, String> {
    let f = Fp::new(7)?;
    let curve = PlaneCurve::fermat(f, 4);
    let points = rational_affine_points(&curve);
    if points.len() < 4 {
        return Err("quartic fixture has too few rational points".into());
    }
    let pairs = [(0, 1), (0, 2), (1, 3), (2, 3)];
    let lines: Vec<_> = pairs
        .iter()
        .map(|&(i, j)| line_through(points[i], points[j], f))
        .collect();
    let cached = curve.line_sections_cached(&lines);
    let direct: Vec<_> = lines
        .iter()
        .map(|&(p, q)| curve.line_section(p, q))
        .collect();
    if direct != cached {
        return Err("cached quartic sections disagree with direct sections".into());
    }
    if direct.iter().any(|section| !has_endpoint_roots(section, f)) {
        return Err("quartic section missed a rational endpoint".into());
    }
    let degrees: Vec<_> = direct.iter().map(Poly::degree).collect();
    Ok(format!("Fermat quartic in characteristic 7 is smooth by its derivatives; cached/direct sections agree on {} two-point lines; endpoint roots checked; degrees={degrees:?}", lines.len()))
}

fn rational_affine_points(curve: &PlaneCurve) -> Vec<Point> {
    let mut points = Vec::new();
    for x in 0..curve.field.order() {
        for y in 0..curve.field.order() {
            let point = Point(x, y, 1);
            if curve.evaluate(point) == 0 {
                points.push(point);
            }
        }
    }
    points
}

fn line_through(a: Point, b: Point, f: Fp) -> (Point, Point) {
    (a, Point(f.sub(b.0, a.0), f.sub(b.1, a.1), f.sub(b.2, a.2)))
}

fn has_endpoint_roots(section: &Poly, f: Fp) -> bool {
    section.coeffs.first().copied().unwrap_or(0) == 0
        && section.coeffs.iter().fold(0, |sum, &c| f.add(sum, c)) == 0
}

fn nodal_probe(
    id: &'static str,
    degree: usize,
    nodes: usize,
    union: bool,
) -> Result<ProbeResult, String> {
    let f = Fp::new(7)?;
    let curve = node_fixture(degree, nodes, f)?;
    let singular = curve.rational_singularities();
    let mut residuals = Vec::new();
    for i in 0..nodes {
        residuals.extend(curve.node_pencil(i as u64)?);
    }
    let mut distinct_lines = BTreeSet::new();
    for node in 0..nodes {
        let a = node as u64;
        for slope in 0..f.order() {
            distinct_lines.insert([f.sub(0, slope), 1, f.mul(a, slope)]);
        }
        distinct_lines.insert([1, 0, f.sub(0, a)]);
    }
    let max_residual = residuals.iter().filter_map(Poly::degree).max().unwrap_or(0);
    let genus_if_ordinary_only = arithmetic_genus(degree) - nodes;
    let detail = if union {
        format!(
            "; unique projective lines across pencils={}",
            distinct_lines.len()
        )
    } else {
        String::new()
    };
    Ok(result(id, format!("degree={degree}; prescribed split rational nodes={}; rational singularities={}; arithmetic genus minus observed nodes={genus_if_ordinary_only}; pencil sections={}; max residual degree={max_residual}{detail}",
        nodes, singular.len(), residuals.len()), NODAL_BLOCKER))
}

fn split_ruling() -> Result<String, String> {
    let f = Fp::new(7)?;
    let a = split_quadric_ruling_cubic(f, 0);
    let b = split_quadric_ruling_cubic(f, 1);
    let pa = a.factor_degrees(f)?.degrees;
    let pb = b.factor_degrees(f)?.degrees;
    if a.degree() != Some(3) || b.degree() != Some(3) {
        return Err("ruling fiber lost cubic degree".into());
    }
    Ok(format!("Q=X0X3-X1X2; two ruling fibers restrict the sample cubic to degree 3; factor degrees={pa:?}/{pb:?}; fiber difference supplies no rank"))
}

fn hyperelliptic_rank() -> Result<String, String> {
    let f = Fp::new(7)?;
    let rows = vec![vec![1, 0, 0], vec![0, 1, 0], vec![1, 1, 0], vec![0, 0, 1]];
    let graph = graph_cycle_count(&[(0, 1), (1, 2), (2, 0), (0, 3), (3, 2)], 4)?;
    Ok(format!(
        "two-large-prime graph nullity={graph}; {} formal rows have rank {}",
        rows.len(),
        rank(&rows, f)?
    ))
}

fn mixed_base() -> Result<String, String> {
    let f = Fp::new(5)?;
    let residual = Poly::new(f, vec![2, 0, 1]).mul(&Poly::new(f, vec![4, 1]), f);
    let factors = residual.factor_degrees(f)?;
    let b1 = residual.staged_smooth(1, f)?;
    let b2 = residual.staged_smooth(2, f)?;
    let candidate = [
        ColdCost {
            setup: 2,
            relation: 12,
            graph: 0,
            linear_algebra: 4,
            descent: 2,
            independent_rank: 2,
        },
        ColdCost {
            setup: 4,
            relation: 8,
            graph: 0,
            linear_algebra: 7,
            descent: 2,
            independent_rank: 2,
        },
    ];
    Ok(format!(
        "factor degrees={:?}; B1={} B2={}; charged toy costs={:?}; cold selector={:?}",
        factors.degrees,
        b1.0,
        b2.0,
        candidate.map(ColdCost::total),
        choose_cold(&candidate, 2)
    ))
}

fn cover_probe(
    id: &'static str,
    n: usize,
    choices: &[usize],
    split: bool,
) -> Result<ProbeResult, String> {
    let f = Fp::new(11)?;
    let cover = if split {
        CubicCover::genus_five_split_sample(f)?
    } else {
        CubicCover::squarefree_sample(f, n)?
    };
    let schedule: Vec<_> = choices
        .iter()
        .map(|&ell| {
            (
                ell,
                cover.line_substitution(ell).degree(),
                cover.residual_degree(ell).unwrap(),
            )
        })
        .collect();
    let genus = if split {
        // Six distinct finite branch points and ramification at infinity.
        7 - 2
    } else {
        cover.one_point_genus()?
    };
    Ok(result(id, format!("char=11; rhs degree={}; branch-derived genus={genus}; (line degree, substitution degree, formal residual degree)={schedule:?}", cover.degree),
        "Equation and degree schedule are checked, but a base divisor, relation replay, factor-base membership, and cold-cost comparison are absent."))
}

fn cap_probe() -> Result<String, String> {
    let small_edges = [(0, 1), (0, 1)];
    let large_edges = [(0, 1), (0, 1), (1, 2), (2, 0)];
    let small = graph_cycle_count(&small_edges, 2)?;
    let large = graph_cycle_count(&large_edges, 3)?;
    let f = Fp::new(7)?;
    let rows_small = vec![vec![1, 0], vec![2, 0]];
    let rows_large = vec![vec![1, 0], vec![2, 0], vec![0, 1]];
    Ok(format!("vertex cap 2: graph nullity={small}, formal rank={}; cap 3: graph nullity={large}, formal rank={}; two extra edges add one rank",
        rank(&rows_small, f)?, rank(&rows_large, f)?))
}

fn quintic() -> Result<String, String> {
    let f = Fp::new(7)?;
    let curve = PlaneCurve::fermat(f, 5);
    let points = rational_affine_points(&curve);
    if points.len() < 3 {
        return Err("quintic fixture has too few rational points".into());
    }
    let lines = [
        line_through(points[0], points[1], f),
        line_through(points[0], points[2], f),
    ];
    let sections = curve.line_sections_cached(&lines);
    if sections
        .iter()
        .any(|section| !has_endpoint_roots(section, f))
    {
        return Err("quintic section missed a rational endpoint".into());
    }
    Ok(format!("Fermat quintic is smooth by derivatives in characteristic 7; {} two-point line sections with endpoint roots and degrees {:?}",
        sections.len(), sections.iter().map(Poly::degree).collect::<Vec<_>>()))
}

fn three_place_core() -> Result<String, String> {
    let f = Fp::new(5)?;
    let quadratic = Poly::new(f, vec![2, 0, 1]);
    let cubic = Poly::new(f, vec![1, 1, 0, 1]);
    let residual = quadratic.mul(&cubic, f);
    let factors = residual.factor_degrees(f)?.degrees;
    let b2 = residual.staged_smooth(2, f)?.0;
    let b3 = residual.staged_smooth(3, f)?.0;
    let rank_b2 = rank(&[vec![1, 0, 0], vec![2, 0, 0]], f)?;
    let rank_b3 = rank(&[vec![1, 0, 0], vec![0, 1, 0], vec![0, 0, 1]], f)?;
    let core_b2 = incidence_two_core(&[vec![1, 1, 0], vec![0, 1, 1], vec![1, 0, 1]])?;
    let core_b3 = incidence_two_core(&[
        vec![1, 1, 0, 0],
        vec![0, 1, 1, 0],
        vec![1, 0, 1, 0],
        vec![0, 0, 0, 1],
    ])?;
    Ok(format!("factor degrees={factors:?}; B2={b2} B3={b3}; toy rank {rank_b2}→{rank_b3}; columns 3→4; incidence cores {core_b2:?}→{core_b3:?}"))
}

fn staged_screen() -> Result<String, String> {
    let f = Fp::new(5)?;
    let quadratic = Poly::new(f, vec![2, 0, 1]);
    let cubic = Poly::new(f, vec![1, 1, 0, 1]);
    let residual = quadratic.mul(&cubic, f).mul(&Poly::new(f, vec![4, 1]), f);
    let full = residual.factor_degrees(f)?;
    let staged = residual.staged_smooth(2, f)?;
    let correct = staged.0 == full.degrees.iter().all(|&d| d <= 2);
    if !correct {
        return Err("staged and full smoothness disagree".into());
    }
    Ok(format!(
        "factor degrees={:?}; 2-smooth={}; staged/full agree={correct}; candidate divisions {}/{}",
        full.degrees, staged.0, staged.1, full.trial_divisions
    ))
}

fn frobenius_probe() -> Result<String, String> {
    let f = Fp::new(7)?;
    let z = QuadraticElement::new(f, 3, 2, 1)?;
    let conjugate = z.frobenius();
    let order_two = conjugate.frobenius() == z;
    let rows = [vec![1, 0], vec![0, 1]];
    let declined = fold_rows(&rows, &[1, 0], None, f).is_err();
    Ok(format!("F_49 element ({},{}sqrt(3)) has conjugate ({},{}sqrt(3)); Frobenius order two={order_two}; unknown-scalar fold declined={declined}",
        z.a, z.b, conjugate.a, conjugate.b))
}

fn heldout_selector() -> String {
    let train = [
        ColdCost {
            setup: 2,
            relation: 4,
            graph: 1,
            linear_algebra: 14,
            descent: 2,
            independent_rank: 3,
        },
        ColdCost {
            setup: 4,
            relation: 7,
            graph: 2,
            linear_algebra: 5,
            descent: 2,
            independent_rank: 3,
        },
    ];
    let heldout = [
        ColdCost {
            setup: 2,
            relation: 5,
            graph: 1,
            linear_algebra: 14,
            descent: 2,
            independent_rank: 3,
        },
        ColdCost {
            setup: 4,
            relation: 8,
            graph: 2,
            linear_algebra: 5,
            descent: 2,
            independent_rank: 3,
        },
    ];
    let proxy = train
        .iter()
        .enumerate()
        .min_by_key(|(_, cost)| cost.relation)
        .map(|(i, _)| i);
    format!("synthetic train relation-only proxy={proxy:?}, cold totals={:?}, selected={:?}; held-out totals={:?}, selected={:?}",
        train.map(ColdCost::total), choose_cold(&train, 3), heldout.map(ColdCost::total), choose_cold(&heldout, 3))
}

pub fn run(id: &str) -> Result<ProbeResult, String> {
    Ok(match id {
        "G2-M" => result("G2-M", signed_support()?, "Support screen is sign invariant; it is not a Kummer relation filter with reconstructed signed divisor replay."),
        "G2-R" => lp_pool("G2-R", false)?,
        "G2-C" => fold_probe("G2-C", false, true)?,
        "G3-M" => result("G3-M", quartic_batch()?, "No Picard hyperplane-column relation replay or measured batch cost."),
        "G3-R" => result("G3-R", hyperelliptic_rank()?, CLASS_BLOCKER),
        "G3-C" => fold_probe("G3-C", true, true)?,
        "G4-M" => result("G4-M", split_ruling()?, "Fibers alone give dependent divisors; mixed sections and Picard relation identities are not implemented."),
        "G4-R" => nodal_probe("G4-R", 5, 2, false)?,
        "G4-C" => result("G4-C", mixed_base()?, COST_BLOCKER),
        "G5-M" => nodal_probe("G5-M", 5, 1, false)?,
        "G5-R" => cover_probe("G5-R", 8, &[1, 2, 3], true)?,
        "G5-C" => result("G5-C", cap_probe()?, COST_BLOCKER),
        "G6-M" => result("G6-M", quintic()?, "No plane-quintic Picard arithmetic or certified relation collector."),
        "G6-R" => cover_probe("G6-R", 7, &[1, 2, 3], false)?,
        "G6-C" => fold_probe("G6-C", true, true)?,
        "G7-M" => nodal_probe("G7-M", 6, 3, true)?,
        "G7-R" => cover_probe("G7-R", 8, &[1, 2, 3], false)?,
        "G7-C" => result("G7-C", three_place_core()?, COST_BLOCKER),
        "G8-M" => nodal_probe("G8-M", 6, 2, true)?,
        "G8-R" => result("G8-R", staged_screen()?, "Exact toy trial divisions do not measure the production distinct-degree factorization path or cold solve."),
        "G8-C" => result("G8-C", frobenius_probe()?, "Frobenius orbit is computed, but subgroup scalar action and Picard relation replay are unknown; folding remains declined."),
        "G9-M" => nodal_probe("G9-M", 6, 1, true)?,
        "G9-R" => cover_probe("G9-R", 10, &[2, 3, 4], false)?,
        "G9-C" => result("G9-C", heldout_selector(), COST_BLOCKER),
        _ => return Err(format!("unknown lead ID: {id}")),
    })
}

pub fn run_all() -> Result<Vec<ProbeResult>, String> {
    IDS.iter().map(|&id| run(id)).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_24_cards_have_executable_and_bounded_screens() {
        let runs = run_all().unwrap();
        assert_eq!(runs.len(), 24);
        assert_eq!(runs.iter().map(|r| r.id).collect::<Vec<_>>(), IDS);
        assert!(runs
            .iter()
            .all(|r| !r.diagnostic.is_empty() && !r.blocker.is_empty()));
    }

    #[test]
    fn invalid_lead_is_rejected() {
        assert!(run("G10-M").is_err());
    }
}
