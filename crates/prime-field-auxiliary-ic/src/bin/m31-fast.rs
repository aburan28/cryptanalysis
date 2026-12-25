// Coordinate-input M31 recovery with cold setup and reusable signed witnesses.
// No target scalar, planted decomposition, or rho fallback is accepted.
use prime_field_auxiliary_ic::*;
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write as _,
    time::{Duration, Instant},
};

fn grouped_base(
    curve: Curve<31>,
    generator: Point,
    order: u64,
    columns: usize,
    group_size: usize,
) -> std::result::Result<(FactorBase<31>, Vec<MultiRelation>), String> {
    if ![2, 4, 8, 16, 32, 64, 96, 128, 192, 384].contains(&group_size) || columns % group_size != 0
    {
        return Err("unsupported group size or group size does not divide columns".into());
    }
    let mut shifts = Vec::with_capacity(group_size - 1);
    let mut scalar = 1u64;
    let mut point = generator;
    for _ in 1..group_size {
        shifts.push((scalar, point));
        scalar = (scalar * 2) % order;
        point = curve
            .add(Some(point), Some(point))
            .map_err(|e| e.to_string())?
            .ok_or("group shift is infinity")?;
    }
    let mut roots = Vec::with_capacity(columns);
    let mut seen = BTreeSet::new();
    let mut witnesses = Vec::with_capacity(columns - columns / group_size);
    let mut x = 1000u64;
    while roots.len() < columns && x < 1_000_000 {
        let root = curve.lift_x(x).map_err(|e| e.to_string())?;
        x += 1;
        let Some(first) = root else { continue };
        let opposite = curve.negate(first).map_err(|e| e.to_string())?;
        let mut points = vec![first];
        for &(_, shift_point) in &shifts {
            let point = curve
                .add(Some(shift_point), Some(opposite))
                .map_err(|e| e.to_string())?;
            let Some(point) = point else { break };
            points.push(point);
        }
        if points.len() != group_size {
            continue;
        }
        let mut local = BTreeSet::new();
        if points
            .iter()
            .any(|point| seen.contains(&point.x()) || !local.insert(point.x()))
        {
            continue;
        }
        let first_index = roots.len();
        for point in &points {
            seen.insert(point.x());
            roots.push(point.x());
        }
        for (j, &(scalar, _)) in shifts.iter().enumerate() {
            witnesses.push((first_index, first_index + j + 1, points[j + 1], scalar));
        }
    }
    if roots.len() != columns {
        return Err("grouped base construction exhausted x search".into());
    }
    let base = FactorBase::without_maps(curve, &roots).map_err(|e| e.to_string())?;
    if base.representatives().len() != columns {
        return Err("grouped base lost a representative".into());
    }
    let positions: BTreeMap<u64, usize> = base
        .representatives()
        .iter()
        .enumerate()
        .map(|(index, point)| (point.x(), index))
        .collect();
    let mut rows = Vec::with_capacity(witnesses.len());
    for (old_i, old_j, actual, scalar) in witnesses {
        let i = positions[&roots[old_i]];
        let j = positions[&roots[old_j]];
        let canonical = base.representatives()[j];
        let negative = canonical != actual;
        if negative && curve.negate(canonical).map_err(|e| e.to_string())? != actual {
            return Err("grouped base orientation mismatch".into());
        }
        rows.push(MultiRelation {
            a: scalar,
            b: 0,
            decomposition: MultiSignedRelation::from_pair(SignedRelation {
                i,
                j,
                negative_i: false,
                negative_j: negative,
            }),
        });
    }
    Ok((base, rows))
}

// Seed target-independent dependencies between unknown-log representatives.
fn graph3_base(
    curve: Curve<31>,
    columns: usize,
    root_count: usize,
) -> std::result::Result<(FactorBase<31>, Vec<MultiRelation>), String> {
    if root_count < 3
        || root_count >= columns
        || columns - root_count > root_count * (root_count - 1) / 2
    {
        return Err("graph roots must support the requested number of distinct pairs".into());
    }
    let mut roots = Vec::with_capacity(columns);
    let mut root_points = Vec::with_capacity(root_count);
    let mut seen = BTreeSet::new();
    let mut x = 1000u64;
    while root_points.len() < root_count && x < 1_000_000 {
        if let Some(point) = curve.lift_x(x).map_err(|e| e.to_string())? {
            if seen.insert(x) {
                roots.push(x);
                root_points.push(point);
            }
        }
        x += 1;
    }
    if root_points.len() != root_count {
        return Err("graph root construction exhausted x search".into());
    }
    let mut witnesses = Vec::with_capacity(columns - root_count);
    let mut pairs = BTreeSet::new();
    'offsets: for offset in 1..root_count {
        for i in 0..root_count {
            let j = (i + offset) % root_count;
            let pair = (i.min(j), i.max(j));
            if !pairs.insert(pair) {
                continue;
            }
            let Some(sum) = curve
                .add(Some(root_points[i]), Some(root_points[j]))
                .map_err(|e| e.to_string())?
            else {
                continue;
            };
            if seen.insert(sum.x()) {
                roots.push(sum.x());
                witnesses.push((i, j, sum));
                if roots.len() == columns {
                    break 'offsets;
                }
            }
        }
    }
    if roots.len() != columns {
        return Err("graph derived construction exhausted distinct sums".into());
    }
    let base = FactorBase::without_maps(curve, &roots).map_err(|e| e.to_string())?;
    if base.representatives().len() != columns {
        return Err("graph base lost a representative".into());
    }
    let positions: BTreeMap<u64, usize> = base
        .representatives()
        .iter()
        .enumerate()
        .map(|(index, point)| (point.x(), index))
        .collect();
    let signed = |point: Point, negated: bool| -> std::result::Result<SignedTerm, String> {
        let index = positions[&point.x()];
        let canonical = base.representatives()[index];
        let negative = if canonical == point {
            false
        } else if curve.negate(canonical).map_err(|e| e.to_string())? == point {
            true
        } else {
            return Err("graph base orientation mismatch".into());
        };
        Ok(SignedTerm {
            index,
            negative: negative ^ negated,
        })
    };
    let mut rows = Vec::with_capacity(witnesses.len());
    for (i, j, sum) in witnesses {
        rows.push(MultiRelation {
            a: 0,
            b: 0,
            decomposition: MultiSignedRelation::new(&[
                signed(root_points[i], false)?,
                signed(root_points[j], false)?,
                signed(sum, true)?,
            ])
            .map_err(|e| e.to_string())?,
        });
    }
    Ok((base, rows))
}

// Each derived representative is the sum of three unknown-log roots.
// The solver checks P_i+P_j+P_k-R_ijk=0 before accepting the row.
fn graph4_base(
    curve: Curve<31>,
    generator: Point,
    order: u64,
    columns: usize,
    root_count: usize,
    shifted: bool,
) -> std::result::Result<(FactorBase<31>, Vec<MultiRelation>), String> {
    if root_count < 4 || root_count >= columns {
        return Err("graph4 roots must be between four and columns minus one".into());
    }
    let mut roots = Vec::with_capacity(columns);
    let mut root_points = Vec::with_capacity(root_count);
    let mut seen_x = BTreeSet::new();
    let mut x = 1000u64;
    while root_points.len() < root_count && x < 1_000_000 {
        if let Some(point) = curve.lift_x(x).map_err(|e| e.to_string())? {
            if seen_x.insert(x) {
                roots.push(x);
                root_points.push(point);
            }
        }
        x += 1;
    }
    if root_points.len() != root_count {
        return Err("graph4 root construction exhausted x search".into());
    }
    let mut witnesses = Vec::with_capacity(columns - root_count);
    let mut triples = BTreeSet::new();
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    let mut apply_shift = |sum: Point| -> std::result::Result<Option<(Point, u64)>, String> {
        if !shifted {
            return Ok(Some((sum, 0)));
        }
        state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut value = state;
        value = (value ^ (value >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        value = (value ^ (value >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        value ^= value >> 31;
        let shift_scalar = 1 + value % (order - 1);
        let shift_point = curve
            .mul(Some(generator), shift_scalar)
            .map_err(|e| e.to_string())?;
        Ok(curve
            .add(Some(sum), shift_point)
            .map_err(|e| e.to_string())?
            .map(|point| (point, shift_scalar)))
    };
    'offsets: for offset in 2..root_count {
        for i in 0..root_count {
            let mut triple = [i, (i + 1) % root_count, (i + offset) % root_count];
            triple.sort_unstable();
            if !triples.insert(triple) {
                continue;
            }
            let pair = curve
                .add(Some(root_points[triple[0]]), Some(root_points[triple[1]]))
                .map_err(|e| e.to_string())?;
            let Some(sum) = curve
                .add(pair, Some(root_points[triple[2]]))
                .map_err(|e| e.to_string())?
            else {
                continue;
            };
            let Some((derived, scalar)) = apply_shift(sum)? else {
                continue;
            };
            if seen_x.insert(derived.x()) {
                roots.push(derived.x());
                witnesses.push((triple, derived, scalar));
                if roots.len() == columns {
                    break 'offsets;
                }
            }
        }
    }
    // The cyclic pass balances roots, but covers only triples containing
    // neighboring vertices. Fill the remaining capacity from all triples.
    if roots.len() < columns {
        'complete: for i in 0..root_count {
            for j in i + 1..root_count {
                for k in j + 1..root_count {
                    let triple = [i, j, k];
                    if !triples.insert(triple) {
                        continue;
                    }
                    let pair = curve
                        .add(Some(root_points[i]), Some(root_points[j]))
                        .map_err(|e| e.to_string())?;
                    let Some(sum) = curve
                        .add(pair, Some(root_points[k]))
                        .map_err(|e| e.to_string())?
                    else {
                        continue;
                    };
                    let Some((derived, scalar)) = apply_shift(sum)? else {
                        continue;
                    };
                    if seen_x.insert(derived.x()) {
                        roots.push(derived.x());
                        witnesses.push((triple, derived, scalar));
                        if roots.len() == columns {
                            break 'complete;
                        }
                    }
                }
            }
        }
    }
    // A shifted basis can reuse one triple with different known shifts.
    // This is a useful cost control, though it approaches a known-log
    // meet-in-the-middle construction as the number of roots decreases.
    if shifted && roots.len() < columns {
        let triple = [0, 1, 2];
        let pair = curve
            .add(Some(root_points[0]), Some(root_points[1]))
            .map_err(|e| e.to_string())?;
        let sum = curve
            .add(pair, Some(root_points[2]))
            .map_err(|e| e.to_string())?
            .ok_or("graph4 repeated triple is infinity")?;
        for _ in 0..columns * 10 {
            let Some((derived, scalar)) = apply_shift(sum)? else {
                continue;
            };
            if seen_x.insert(derived.x()) {
                roots.push(derived.x());
                witnesses.push((triple, derived, scalar));
                if roots.len() == columns {
                    break;
                }
            }
        }
    }
    if roots.len() != columns {
        return Err("graph4 construction exhausted distinct triple sums".into());
    }
    let base = FactorBase::without_maps(curve, &roots).map_err(|e| e.to_string())?;
    if base.representatives().len() != columns {
        return Err("graph4 base lost a representative".into());
    }
    let positions: BTreeMap<u64, usize> = base
        .representatives()
        .iter()
        .enumerate()
        .map(|(index, point)| (point.x(), index))
        .collect();
    let signed = |point: Point, negated: bool| -> std::result::Result<SignedTerm, String> {
        let index = positions[&point.x()];
        let canonical = base.representatives()[index];
        let negative = if canonical == point {
            false
        } else if curve.negate(canonical).map_err(|e| e.to_string())? == point {
            true
        } else {
            return Err("graph4 base orientation mismatch".into());
        };
        Ok(SignedTerm {
            index,
            negative: negative ^ negated,
        })
    };
    let mut rows = Vec::with_capacity(witnesses.len());
    for (triple, sum, scalar) in witnesses {
        rows.push(MultiRelation {
            a: (order - scalar) % order,
            b: 0,
            decomposition: MultiSignedRelation::new(&[
                signed(root_points[triple[0]], false)?,
                signed(root_points[triple[1]], false)?,
                signed(root_points[triple[2]], false)?,
                signed(sum, true)?,
            ])
            .map_err(|e| e.to_string())?,
        });
    }
    Ok((base, rows))
}

// Four-term seed rows with unknown-log roots only: +/-2P_i +/-P_j - R = 0.
fn graph4_doubled_base(
    curve: Curve<31>,
    columns: usize,
    root_count: usize,
) -> std::result::Result<(FactorBase<31>, Vec<MultiRelation>), String> {
    if root_count < 3 || root_count >= columns {
        return Err("doubled graph roots must be between three and columns minus one".into());
    }
    let mut roots = Vec::with_capacity(columns);
    let mut root_points = Vec::with_capacity(root_count);
    let mut seen_x = BTreeSet::new();
    let mut x = 1000u64;
    while root_points.len() < root_count && x < 1_000_000 {
        if let Some(point) = curve.lift_x(x).map_err(|e| e.to_string())? {
            if seen_x.insert(x) {
                roots.push(x);
                root_points.push(point);
            }
        }
        x += 1;
    }
    if root_points.len() != root_count {
        return Err("doubled graph root construction exhausted x search".into());
    }
    let doubles: Vec<_> = root_points
        .iter()
        .map(|&point| {
            curve
                .add(Some(point), Some(point))
                .map_err(|e| e.to_string())?
                .ok_or("doubled graph root has order two".to_string())
        })
        .collect::<std::result::Result<_, _>>()?;
    let mut witnesses = Vec::with_capacity(columns - root_count);
    'pairs: for (i, &double_i) in doubles.iter().enumerate() {
        for (j, &point_j) in root_points.iter().enumerate() {
            if i == j {
                continue;
            }
            for negative_i in [false, true] {
                for negative_j in [false, true] {
                    let twice = if negative_i {
                        curve.negate(double_i).map_err(|e| e.to_string())?
                    } else {
                        double_i
                    };
                    let once = if negative_j {
                        curve.negate(point_j).map_err(|e| e.to_string())?
                    } else {
                        point_j
                    };
                    let Some(sum) = curve
                        .add(Some(twice), Some(once))
                        .map_err(|e| e.to_string())?
                    else {
                        continue;
                    };
                    if seen_x.insert(sum.x()) {
                        roots.push(sum.x());
                        witnesses.push((i, j, negative_i, negative_j, sum));
                        if roots.len() == columns {
                            break 'pairs;
                        }
                    }
                }
            }
        }
    }
    if roots.len() != columns {
        return Err("doubled graph exhausted distinct signed sums".into());
    }
    let base = FactorBase::without_maps(curve, &roots).map_err(|e| e.to_string())?;
    if base.representatives().len() != columns {
        return Err("doubled graph base lost a representative".into());
    }
    let positions: BTreeMap<u64, usize> = base
        .representatives()
        .iter()
        .enumerate()
        .map(|(index, point)| (point.x(), index))
        .collect();
    let signed = |point: Point, negated: bool| -> std::result::Result<SignedTerm, String> {
        let index = positions[&point.x()];
        let canonical = base.representatives()[index];
        let negative = if canonical == point {
            false
        } else if curve.negate(canonical).map_err(|e| e.to_string())? == point {
            true
        } else {
            return Err("doubled graph base orientation mismatch".into());
        };
        Ok(SignedTerm {
            index,
            negative: negative ^ negated,
        })
    };
    let mut rows = Vec::with_capacity(witnesses.len());
    for (i, j, negative_i, negative_j, sum) in witnesses {
        rows.push(MultiRelation {
            a: 0,
            b: 0,
            decomposition: MultiSignedRelation::new(&[
                signed(root_points[i], negative_i)?,
                signed(root_points[i], negative_i)?,
                signed(root_points[j], negative_j)?,
                signed(sum, true)?,
            ])
            .map_err(|e| e.to_string())?,
        });
    }
    Ok((base, rows))
}

// A sparse addition DAG spreads parent use across the growing unknown-log
// basis. Every new point contributes a checked A+B+C-R=0 four-term row.
fn graph4_dag_base(
    curve: Curve<31>,
    columns: usize,
    root_count: usize,
    base_seed: u64,
    signed_edges: bool,
    power_anchors: bool,
    torus_roots: bool,
) -> std::result::Result<(FactorBase<31>, Vec<MultiRelation>), String> {
    if root_count < 4 || root_count >= columns {
        return Err("graph4 DAG roots must be between four and columns minus one".into());
    }
    let mut roots = Vec::with_capacity(columns);
    let mut points = Vec::with_capacity(columns);
    let mut seen_x = BTreeSet::new();
    if torus_roots {
        let mut selected = None;
        for depth in 1..=15 {
            let fiber = FactorBase::torus(curve, depth, None, Backend::Scalar)
                .map_err(|e| e.to_string())?;
            if fiber.representatives().len() >= root_count {
                selected = Some(fiber);
                break;
            }
        }
        let fiber = selected.ok_or("torus fiber did not supply enough graph roots")?;
        for point in fiber.representatives().iter().take(root_count) {
            roots.push(point.x());
            points.push(*point);
            seen_x.insert(point.x());
        }
    } else {
        let mut x = 1000u64;
        while points.len() < root_count && x < 1_000_000 {
            if let Some(point) = curve.lift_x(x).map_err(|e| e.to_string())? {
                if seen_x.insert(x) {
                    roots.push(x);
                    points.push(point);
                }
            }
            x += 1;
        }
    }
    if points.len() != root_count {
        return Err("graph4 DAG root construction exhausted x search".into());
    }
    // Seed 1 retains the previously published graph exactly. Other seeds use
    // a separate SplitMix64 stream so even the zero seed is nondegenerate.
    let mut state = if base_seed == 1 {
        0x243f_6a88_85a3_08d3u64
    } else {
        base_seed
    };
    let mut next = |bound: usize| {
        if base_seed == 1 {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state as usize) % bound
        } else {
            state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut value = state;
            value = (value ^ (value >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            value = (value ^ (value >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            ((value ^ (value >> 31)) as usize) % bound
        }
    };
    let mut witnesses = Vec::with_capacity(columns - root_count);
    if power_anchors {
        // The repeated-parent row P+P+P-3P=0 costs one column while giving
        // later random triples a wider range of unknown-root coefficients.
        for root in 0..root_count {
            let mut parent = root;
            for _ in 0..3 {
                if points.len() == columns {
                    break;
                }
                let twice = curve
                    .add(Some(points[parent]), Some(points[parent]))
                    .map_err(|e| e.to_string())?;
                let Some(sum) = curve
                    .add(twice, Some(points[parent]))
                    .map_err(|e| e.to_string())?
                else {
                    break;
                };
                if !seen_x.insert(sum.x()) {
                    break;
                }
                roots.push(sum.x());
                points.push(sum);
                witnesses.push(([parent; 3], [false; 3], sum));
                parent = points.len() - 1;
            }
        }
    }
    for _ in 0..columns * 100 {
        if points.len() == columns {
            break;
        }
        let count = points.len();
        let i = next(count);
        let mut j = next(count);
        while j == i {
            j = next(count);
        }
        let mut k = next(count);
        while k == i || k == j {
            k = next(count);
        }
        let negative = if signed_edges {
            [next(2) != 0, next(2) != 0, next(2) != 0]
        } else {
            [false; 3]
        };
        let signed_point = |index: usize, negate: bool| -> std::result::Result<Point, String> {
            if negate {
                curve.negate(points[index]).map_err(|e| e.to_string())
            } else {
                Ok(points[index])
            }
        };
        let pair = curve
            .add(
                Some(signed_point(i, negative[0])?),
                Some(signed_point(j, negative[1])?),
            )
            .map_err(|e| e.to_string())?;
        let Some(sum) = curve
            .add(pair, Some(signed_point(k, negative[2])?))
            .map_err(|e| e.to_string())?
        else {
            continue;
        };
        if seen_x.insert(sum.x()) {
            roots.push(sum.x());
            points.push(sum);
            witnesses.push(([i, j, k], negative, sum));
        }
    }
    if points.len() != columns {
        return Err("graph4 DAG exhausted distinct derived points".into());
    }
    let base = FactorBase::without_maps(curve, &roots).map_err(|e| e.to_string())?;
    if base.representatives().len() != columns {
        return Err("graph4 DAG base lost a representative".into());
    }
    let positions: BTreeMap<u64, usize> = base
        .representatives()
        .iter()
        .enumerate()
        .map(|(index, point)| (point.x(), index))
        .collect();
    let signed = |point: Point, negated: bool| -> std::result::Result<SignedTerm, String> {
        let index = positions[&point.x()];
        let canonical = base.representatives()[index];
        let negative = if canonical == point {
            false
        } else if curve.negate(canonical).map_err(|e| e.to_string())? == point {
            true
        } else {
            return Err("graph4 DAG base orientation mismatch".into());
        };
        Ok(SignedTerm {
            index,
            negative: negative ^ negated,
        })
    };
    let mut rows = Vec::with_capacity(witnesses.len());
    for (parents, negative, sum) in witnesses {
        rows.push(MultiRelation {
            a: 0,
            b: 0,
            decomposition: MultiSignedRelation::new(&[
                signed(points[parents[0]], negative[0])?,
                signed(points[parents[1]], negative[1])?,
                signed(points[parents[2]], negative[2])?,
                signed(sum, true)?,
            ])
            .map_err(|e| e.to_string())?,
        });
    }
    Ok((base, rows))
}

fn phases(p: &SearchPhases) -> String {
    format!("{{\"initialization\":{},\"target_walk\":{},\"decomposition\":{},\"row_validation\":{},\"elimination\":{},\"certificate_replay\":{},\"bookkeeping\":{},\"total\":{},\"clock_reads\":{}}}",p.initialization.as_nanos(),p.target_walk.as_nanos(),p.decomposition.as_nanos(),p.row_validation.as_nanos(),p.graph_recovery.as_nanos(),p.certificate_replay.as_nanos(),p.bookkeeping.as_nanos(),p.total.as_nanos(),p.clock_reads)
}
fn pair_stats(s: &PairIndexStats) -> String {
    format!("{{\"constructed_pairs\":{},\"entries\":{},\"collision_witnesses\":{},\"generated_candidates\":{},\"lookups\":{},\"hits\":{},\"cache_hits\":{},\"group_replays\":{}}}",s.constructed_pairs,s.entries,s.collision_witnesses,s.generated_candidates,s.lookups,s.hits,s.cache_hits,s.group_replays)
}
fn statistics(s: &SearchStats) -> String {
    format!("{{\"queries\":{},\"generated_targets\":{},\"relations\":{},\"matrix_rank\":{},\"proof_nodes\":{},\"duplicate_rows\":{},\"lane_rounds\":{}}}",s.queries,s.generated_targets,s.relations,s.matrix_rank,s.proof_nodes,s.duplicate_rows,s.lane_rounds)
}
fn certificate(c: &MultiCertificate) -> String {
    let mut out=format!("{{\"summands\":{},\"order\":{},\"generator\":[{},{}],\"target\":[{},{}],\"scalar\":{},\"weights\":{:?},\"relations\":[",c.summands,c.order,c.generator.x(),c.generator.y(),c.target.x(),c.target.y(),c.scalar,c.weights);
    for (i, r) in c.relations.iter().enumerate() {
        if i > 0 {
            out.push(',');
        }
        write!(out, "{{\"a\":{},\"b\":{},\"terms\":[", r.a, r.b).unwrap();
        for (j, t) in r.decomposition.summands().iter().enumerate() {
            if j > 0 {
                out.push(',');
            }
            write!(
                out,
                "{{\"column\":{},\"sign\":{}}}",
                t.index,
                if t.negative { -1 } else { 1 }
            )
            .unwrap();
        }
        out.push_str("]}");
    }
    out.push_str("]}");
    out
}
fn main() -> std::process::ExitCode {
    if std::env::args().any(|a| a == "--help" || a == "-h") {
        println!("Usage: m31-fast --qx X --qy Y [--seed N] [--columns B] [--summands 2|3|4]\nFixed E/Fp: p=2147483647, a=2, b=14, N=2147505293, G=(1,814455902).\nDefaults: B256, m2, interval base, signed pair index, 4M queries, 5s online.\nOptions: --base interval|random|torus|grouped|graph3|graph4|graph4shift|graph4double|graph4dag|graph4dag-signed|graph4powerdag|graph4powerdag-signed|graph4powerdag-torus|graph4powerdag-torus-signed --base-seed N --method indexed|direct\n         --max-queries N --max-ms N --lanes 1..1024 --chunk 1..16384 --bitmap-bits 20|22 --group-size 2|4|8|16|32|64|96|128|192|384 --graph-roots N --profile\nExit: 0 solved and replayed; 1 bounded incomplete; 2 invalid input/error.\nJSON stdout includes the full certificate; no target scalar or rho fallback.");
        return std::process::ExitCode::SUCCESS;
    }
    match run() {
        Ok(true) => std::process::ExitCode::SUCCESS,
        Ok(false) => std::process::ExitCode::FAILURE,
        Err(error) => {
            eprintln!("m31-fast: {error}");
            std::process::ExitCode::from(2)
        }
    }
}
fn parse<T: std::str::FromStr>(flag: &str, value: &str) -> std::result::Result<T, String> {
    value
        .parse()
        .map_err(|_| format!("{flag} requires a valid unsigned integer"))
}
fn run() -> std::result::Result<bool, String> {
    let start = Instant::now();
    let args: Vec<String> = std::env::args().collect();
    let mut qx = None;
    let mut qy = None;
    let mut columns = 256usize;
    let mut summands = 2u8;
    let mut seed = 0u64;
    let mut base_seed = 1u64;
    let mut max_ms = 5000u64;
    let mut max_queries = 4_000_000;
    let mut lanes = 64usize;
    let mut chunk = 64usize;
    let mut bitmap_bits = 20usize;
    let mut group_size = 4usize;
    let mut graph_roots = 96usize;
    let mut method = "indexed";
    let mut base_kind = "interval";
    let mut profile = false;
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--profile" {
            profile = true;
            i += 1;
            continue;
        }
        let value = args
            .get(i + 1)
            .ok_or_else(|| format!("{} needs a value", args[i]))?;
        match args[i].as_str() {
            "--qx" => qx = Some(parse(&args[i], value)?),
            "--qy" => qy = Some(parse(&args[i], value)?),
            "--columns" => columns = parse(&args[i], value)?,
            "--summands" => summands = parse(&args[i], value)?,
            "--seed" => seed = parse(&args[i], value)?,
            "--base-seed" => base_seed = parse(&args[i], value)?,
            "--max-ms" => max_ms = parse(&args[i], value)?,
            "--max-queries" => max_queries = parse(&args[i], value)?,
            "--lanes" => lanes = parse(&args[i], value)?,
            "--chunk" => chunk = parse(&args[i], value)?,
            "--bitmap-bits" => bitmap_bits = parse(&args[i], value)?,
            "--group-size" => group_size = parse(&args[i], value)?,
            "--graph-roots" => graph_roots = parse(&args[i], value)?,
            "--method" => method = value,
            "--base" => base_kind = value,
            _ => return Err(format!("unknown flag {}", args[i])),
        };
        i += 2;
    }
    if !(2..=4).contains(&summands) || !(1..=2048).contains(&columns) {
        return Err("summands must be 2..=4 and columns 1..=2048".into());
    }
    if !(1..=1024).contains(&lanes) || !(1..=16384).contains(&chunk) {
        return Err("lanes must be 1..=1024 and chunk 1..=16384".into());
    }
    if bitmap_bits != 20 && bitmap_bits != 22 {
        return Err("bitmap bits must be 20 or 22".into());
    }
    if method != "indexed" && method != "direct" {
        return Err("method must be indexed or direct".into());
    }
    if ![
        "interval",
        "random",
        "torus",
        "grouped",
        "graph3",
        "graph4",
        "graph4shift",
        "graph4double",
        "graph4dag",
        "graph4dag-signed",
        "graph4powerdag",
        "graph4powerdag-signed",
        "graph4powerdag-torus",
        "graph4powerdag-torus-signed",
    ]
    .contains(&base_kind)
    {
        return Err(
            "base must be interval, random, torus, grouped, graph3, graph4, graph4shift, graph4double, graph4dag, graph4dag-signed, graph4powerdag, graph4powerdag-signed, graph4powerdag-torus or graph4powerdag-torus-signed".into(),
        );
    }
    if base_kind == "grouped" && (method != "indexed" || summands != 2 || profile) {
        return Err("grouped base needs indexed m2 without profiling".into());
    }
    if base_kind == "graph3" && (method != "indexed" || summands != 3 || profile) {
        return Err("graph3 base needs indexed m3 without profiling".into());
    }
    if [
        "graph4",
        "graph4shift",
        "graph4double",
        "graph4dag",
        "graph4dag-signed",
        "graph4powerdag",
        "graph4powerdag-signed",
        "graph4powerdag-torus",
        "graph4powerdag-torus-signed",
    ]
    .contains(&base_kind)
        && (method != "indexed" || summands != 4 || profile)
    {
        return Err("graph4 bases need indexed m4 without profiling".into());
    }
    let c = Curve::<31>::new(2, 14).unwrap();
    let n = 2147505293;
    let g = c.point(1, 814455902).unwrap();
    let q = c
        .point(
            qx.ok_or("public --qx is required")?,
            qy.ok_or("public --qy is required")?,
        )
        .map_err(|e| e.to_string())?;
    let prep = Instant::now();
    let mut torus_depth = None;
    let mut seed_rows = Vec::new();
    let base = match base_kind {
        "interval" => {
            let roots: Vec<_> = (0..c.modulus())
                .filter(|x| c.lift_x(*x).unwrap().is_some())
                .take(columns)
                .collect();
            FactorBase::without_maps(c, &roots).map_err(|e| e.to_string())?
        }
        "random" => {
            FactorBase::random_control(c, n, g, columns, base_seed, 1000000)
                .map_err(|e| e.to_string())?
                .0
        }
        "torus" => {
            let mut found = None;
            for depth in 1..=15 {
                let b = FactorBase::torus(c, depth, None, Backend::Scalar)
                    .map_err(|e| e.to_string())?;
                if b.representatives().len() >= columns {
                    let roots: Vec<_> = b.representatives()[..columns]
                        .iter()
                        .map(|p| p.x())
                        .collect();
                    found = Some(FactorBase::without_maps(c, &roots).map_err(|e| e.to_string())?);
                    torus_depth = Some(depth);
                    break;
                }
            }
            found.ok_or("requested torus subset is unattainable")?
        }
        "grouped" => {
            let (base, rows) = grouped_base(c, g, n, columns, group_size)?;
            seed_rows = rows;
            base
        }
        "graph3" => {
            let (base, rows) = graph3_base(c, columns, graph_roots)?;
            seed_rows = rows;
            base
        }
        "graph4" => {
            let (base, rows) = graph4_base(c, g, n, columns, graph_roots, false)?;
            seed_rows = rows;
            base
        }
        "graph4shift" => {
            let (base, rows) = graph4_base(c, g, n, columns, graph_roots, true)?;
            seed_rows = rows;
            base
        }
        "graph4double" => {
            let (base, rows) = graph4_doubled_base(c, columns, graph_roots)?;
            seed_rows = rows;
            base
        }
        "graph4dag" => {
            let (base, rows) =
                graph4_dag_base(c, columns, graph_roots, base_seed, false, false, false)?;
            seed_rows = rows;
            base
        }
        "graph4dag-signed" => {
            let (base, rows) =
                graph4_dag_base(c, columns, graph_roots, base_seed, true, false, false)?;
            seed_rows = rows;
            base
        }
        "graph4powerdag" => {
            let (base, rows) =
                graph4_dag_base(c, columns, graph_roots, base_seed, false, true, false)?;
            seed_rows = rows;
            base
        }
        "graph4powerdag-signed" => {
            let (base, rows) =
                graph4_dag_base(c, columns, graph_roots, base_seed, true, true, false)?;
            seed_rows = rows;
            base
        }
        "graph4powerdag-torus" => {
            let (base, rows) =
                graph4_dag_base(c, columns, graph_roots, base_seed, false, true, true)?;
            seed_rows = rows;
            base
        }
        "graph4powerdag-torus-signed" => {
            let (base, rows) =
                graph4_dag_base(c, columns, graph_roots, base_seed, true, true, true)?;
            seed_rows = rows;
            base
        }
        _ => unreachable!("base validated above"),
    };
    let base_ns = prep.elapsed().as_nanos();
    let prepared_at = Instant::now();
    let prepared = PreparedSolver::new(&base, n, g).map_err(|e| e.to_string())?;
    let preparation_ns = prepared_at.elapsed().as_nanos();
    let build = Instant::now();
    let index = if method == "indexed" {
        Some(
            PairIndex::new_with_bitmap_bits(&base, 4_194_304, chunk, bitmap_bits)
                .map_err(|e| e.to_string())?,
        )
    } else {
        None
    };
    let index_ns = build.elapsed().as_nanos();
    let setup_stats = index
        .as_ref()
        .map_or("null".into(), |x| pair_stats(x.stats()));
    let config = Config {
        seed,
        max_queries,
        walk_lanes: lanes,
        max_duration: Some(Duration::from_millis(max_ms)),
        ..Config::default()
    };
    let online = Instant::now();
    let (outcome, probe_stats, phase) = if let Some(index) = &index {
        if profile {
            let (o, s, p) = prepared
                .solve_multi_indexed_profiled(summands, q, &config, index)
                .map_err(|e| e.to_string())?;
            (o, pair_stats(&s), phases(&p))
        } else {
            let (o, s) = if seed_rows.is_empty() {
                prepared.solve_multi_indexed(summands, q, &config, index)
            } else {
                prepared.solve_multi_indexed_seeded(summands, q, &config, index, &seed_rows)
            }
            .map_err(|e| e.to_string())?;
            (o, pair_stats(&s), "null".into())
        }
    } else if profile {
        let (o, p) = prepared
            .solve_multi_profiled(summands, q, &config)
            .map_err(|e| e.to_string())?;
        (o, "null".into(), phases(&p))
    } else {
        (
            prepared
                .solve_multi(summands, q, &config)
                .map_err(|e| e.to_string())?,
            "null".into(),
            "null".into(),
        )
    };
    let online_ns = online.elapsed().as_nanos();
    let replay = Instant::now();
    let (status, proof, scalar, reason) = match &outcome {
        MultiSolveOutcome::Solved {
            certificate: proof, ..
        } => {
            verify_multi_certificate(&base, proof).map_err(|e| e.to_string())?;
            (
                "solved",
                Some(proof),
                Some(proof.scalar),
                "null".to_string(),
            )
        }
        MultiSolveOutcome::Exhausted { reason, .. } => {
            ("incomplete", None, None, format!("\"{reason:?}\""))
        }
    };
    let extra_replay_ns = replay.elapsed().as_nanos();
    let stats = statistics(outcome.stats());
    let proof = proof.map_or("null".into(), certificate);
    let scalar = scalar.map_or("null".into(), |x| x.to_string());
    let points: Vec<_> = base
        .representatives()
        .iter()
        .map(|p| [p.x(), p.y()])
        .collect();
    drop(outcome);
    drop(index);
    drop(base);
    let cold_ns = start.elapsed().as_nanos();
    println!("{{\"schema\":\"m31-e2e-native/v1\",\"p\":2147483647,\"a\":2,\"b\":14,\"n\":{n},\"G\":[1,814455902],\"Q\":[{},{}],\"method\":\"{method}\",\"base_kind\":\"{base_kind}\",\"torus_subset_depth\":{},\"columns\":{columns},\"summands\":{summands},\"seed\":{seed},\"base_seed\":{base_seed},\"group_size\":{group_size},\"graph_roots\":{graph_roots},\"seed_relations\":{},\"max_ms\":{max_ms},\"max_queries\":{max_queries},\"lanes\":{lanes},\"chunk\":{chunk},\"bitmap_bits\":{bitmap_bits},\"status\":\"{status}\",\"scalar\":{scalar},\"stop_reason\":{reason},\"base_construction_ns\":{base_ns},\"group_preparation_ns\":{preparation_ns},\"pair_index_ns\":{index_ns},\"online_ns\":{online_ns},\"extra_certificate_replay_ns\":{extra_replay_ns},\"cold_to_report_ns\":{cold_ns},\"cold_scope\":\"main-entry through result serialization preparation and math teardown; final stdout emission and runtime startup excluded\",\"setup_pair_counts\":{setup_stats},\"online_pair_counts\":{probe_stats},\"phase_profile_ns\":{phase},\"work\":{stats},\"base_points\":{points:?},\"certificate\":{proof},\"producer_only\":true}}",q.x(),q.y(),torus_depth.map_or("null".into(),|d|d.to_string()),seed_rows.len());
    Ok(status == "solved")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dag_base_seed_changes_exact_zero_rows() {
        let curve = Curve::<31>::new(2, 14).unwrap();
        for (signed, power, torus) in [
            (false, false, false),
            (true, false, false),
            (false, true, false),
            (true, true, false),
            (false, true, true),
            (true, true, true),
        ] {
            let mut bases = Vec::new();
            for seed in [0, 1, 2] {
                let (base, rows) =
                    graph4_dag_base(curve, 32, 5, seed, signed, power, torus).unwrap();
                assert_eq!(rows.len(), 27);
                for row in &rows {
                    assert_eq!((row.a, row.b), (0, 0));
                    let mut sum = None;
                    for term in row.decomposition.summands() {
                        let mut point = base.representatives()[term.index];
                        if term.negative {
                            point = curve.negate(point).unwrap();
                        }
                        sum = curve.add(sum, Some(point)).unwrap();
                    }
                    assert_eq!(sum, None);
                }
                let (repeat, repeat_rows) =
                    graph4_dag_base(curve, 32, 5, seed, signed, power, torus).unwrap();
                assert_eq!(base.representatives(), repeat.representatives());
                assert_eq!(rows, repeat_rows);
                bases.push(base.representatives().to_vec());
            }
            assert_ne!(bases[0], bases[1]);
            assert_ne!(bases[1], bases[2]);
        }
    }

    #[test]
    fn default_seed_retains_legacy_graph_fixture() {
        let curve = Curve::<31>::new(2, 14).unwrap();
        let (base, _) = graph4_dag_base(curve, 32, 5, 1, true, true, false).unwrap();
        let points = base.representatives();
        assert_eq!(
            [0, 5, 10, 15, 20, 25, 31].map(|i| points[i].x()),
            [1002, 27782015, 409157343, 888217651, 1310519455, 1529532863, 1878230383]
        );
    }
}
