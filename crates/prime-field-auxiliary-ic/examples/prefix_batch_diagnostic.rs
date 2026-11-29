//! Deterministic structural diagnostic for batched fixed-prefix decomposition.
//!
//! This prints exact setup/screen/lookup/replay counts and checks every
//! returned relation against native decomposition. It records no wall time and
//! is not a performance benchmark.
use prime_field_auxiliary_ic::*;

fn all_affine_points<const B: u32>(curve: Curve<B>) -> Vec<Point> {
    let mut points = Vec::new();
    for x in 0..curve.modulus() {
        if let Some(point) = curve.lift_x(x).expect("field input") {
            points.push(point);
            let negative = curve.negate(point).expect("point input");
            if negative != point {
                points.push(negative);
            }
        }
    }
    points
}

fn auxiliary_base() -> FactorBase<7> {
    FactorBase::new(
        Curve::<7>::new(2, 51).expect("curve"),
        vec![
            AuxiliaryMap {
                r: 0,
                offset: 0,
                residue: 1,
            },
            AuxiliaryMap {
                r: 2,
                offset: 6,
                residue: 8,
            },
            AuxiliaryMap {
                r: 70,
                offset: 71,
                residue: 70,
            },
        ],
        38,
        &[3, 111, 78, 67, 85, 119, 57, 91],
        Backend::Scalar,
    )
    .expect("auxiliary base")
}

fn prefixes<const B: u32>(base: &FactorBase<B>, arity: u8) -> Vec<FixedPrefix> {
    let columns = base.representatives().len();
    let mut prefixes = Vec::new();
    if arity == 3 {
        for index in 0..columns {
            for negative in [false, true] {
                prefixes.push(FixedPrefix::one(SignedTerm { index, negative }));
            }
        }
    } else {
        for i in 0..columns {
            for negative_i in [false, true] {
                for j in i..columns {
                    for negative_j in [false, true] {
                        if i == j && negative_i != negative_j {
                            continue;
                        }
                        prefixes.push(FixedPrefix::two(
                            SignedTerm {
                                index: i,
                                negative: negative_i,
                            },
                            SignedTerm {
                                index: j,
                                negative: negative_j,
                            },
                        ));
                    }
                }
            }
        }
    }
    prefixes
}

fn run<const B: u32>(label: &str, base: FactorBase<B>, targets: &[Point], arity: u8) -> Result<()> {
    let index = PairIndex::new(&base, 1 << 18, 64)?;
    let prefixes = prefixes(&base, arity);
    let mut workspace = index.workspace();
    let (relations, stats) =
        index.decompose_targets_with_fixed_prefixes(targets, &prefixes, &mut workspace)?;
    let mut native_workspace = index.workspace();
    for (&target, relation) in targets.iter().zip(&relations) {
        let native = index.decompose(arity, target, &mut native_workspace)?;
        assert_eq!(relation.is_some(), native.is_some());
        if let Some(relation) = relation {
            assert!(base.check_multi_relation(Some(target), *relation));
        }
    }
    println!(
        "{label},{arity},{},{},{},{},{},{},{},{},{},{},{},{},{}",
        base.representatives().len(),
        stats.targets,
        stats.prefixes,
        stats.pair_index_constructed_pairs,
        stats.prefix_setup_group_additions,
        stats.prefix_setup_batches,
        stats.residual_batches,
        stats.residual_candidates,
        stats.bitmap_positive_candidates,
        stats.exact_index_lookups,
        stats.suffix_witnesses_considered,
        stats.full_group_replays,
        stats.hits,
    );
    Ok(())
}

fn main() -> Result<()> {
    println!(
        "encoding,arity,columns,targets,prefixes,pair_setup,prefix_setup,prefix_setup_batches,residual_batches,residual_candidates,bitmap_positive,exact_lookups,suffix_witnesses,full_replays,hits"
    );
    let toy = Curve::<7>::new(2, 51)?;
    let toy_targets = all_affine_points(toy);
    let generator = toy.point(3, 46)?;
    let (random, _) = FactorBase::random_control(toy, 109, generator, 5, 701, 1 << 16)?;
    for (label, base) in [
        ("auxiliary-map", auxiliary_base()),
        (
            "multiplicative-18",
            FactorBase::multiplicative(toy, 18, 1, Backend::Scalar)?,
        ),
        ("torus-3", FactorBase::torus(toy, 3, None, Backend::Scalar)?),
        ("random-5", random),
    ] {
        run(label, base, &toy_targets, 3)?;
        let base = match label {
            "auxiliary-map" => auxiliary_base(),
            "multiplicative-18" => FactorBase::multiplicative(toy, 18, 1, Backend::Scalar)?,
            "torus-3" => FactorBase::torus(toy, 3, None, Backend::Scalar)?,
            "random-5" => FactorBase::random_control(toy, 109, generator, 5, 701, 1 << 16)?.0,
            _ => unreachable!(),
        };
        run(label, base, &toy_targets, 4)?;
    }

    let m31 = Curve::<31>::new(2, 14)?;
    let roots: Vec<_> = (1..=128).collect();
    let base = FactorBase::without_maps(m31, &roots)?;
    let mut targets = Vec::new();
    let mut state = 0x6a09e667f3bcc909u64;
    while targets.len() < 64 {
        state = state
            .wrapping_mul(0x9e3779b97f4a7c15)
            .wrapping_add(0xbf58476d1ce4e5b9);
        if let Some(target) = m31.lift_x(state % m31.modulus()).expect("field input") {
            targets.push(target);
        }
    }
    run("m31-direct-bitmap", base, &targets, 3)
}
