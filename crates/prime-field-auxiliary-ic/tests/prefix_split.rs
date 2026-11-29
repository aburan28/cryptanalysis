//! Exhaustive fixed-variable split checks for the chained-S3 pair index.
use prime_field_auxiliary_ic::*;

fn all_affine_points<const B: u32>(curve: Curve<B>) -> Vec<Point> {
    let mut points = Vec::new();
    for x in 0..curve.modulus() {
        if let Some(point) = curve.lift_x(x).unwrap() {
            points.push(point);
            let negative = curve.negate(point).unwrap();
            if negative != point {
                points.push(negative);
            }
        }
    }
    points
}

fn auxiliary_base() -> FactorBase<7> {
    FactorBase::new(
        Curve::<7>::new(2, 51).unwrap(),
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
    .unwrap()
}

fn one_term_prefixes<const B: u32>(base: &FactorBase<B>) -> Vec<FixedPrefix> {
    let mut prefixes = Vec::new();
    for index in 0..base.representatives().len() {
        for negative in [false, true] {
            prefixes.push(FixedPrefix::one(SignedTerm { index, negative }));
        }
    }
    prefixes
}

fn two_term_prefixes<const B: u32>(base: &FactorBase<B>) -> Vec<FixedPrefix> {
    let mut prefixes = Vec::new();
    let columns = base.representatives().len();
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
    prefixes
}

fn check_batch<const B: u32>(base: FactorBase<B>) {
    let targets = all_affine_points(base.curve());
    let index = PairIndex::new(&base, 1 << 18, 16).unwrap();
    let columns = base.representatives().len();
    assert_eq!(index.stats().constructed_pairs, (columns * columns) as u64);

    for (arity, prefixes) in [(3, one_term_prefixes(&base)), (4, two_term_prefixes(&base))] {
        let expected_prefixes = if arity == 3 {
            2 * columns
        } else {
            2 * columns * columns
        };
        assert_eq!(prefixes.len(), expected_prefixes);
        let mut batch_workspace = index.workspace();
        let (relations, stats) = index
            .decompose_targets_with_fixed_prefixes(&targets, &prefixes, &mut batch_workspace)
            .unwrap();
        assert_eq!(relations.len(), targets.len());
        assert_eq!(stats.targets, targets.len());
        assert_eq!(stats.prefixes, prefixes.len());
        assert_eq!(
            stats.pair_index_constructed_pairs,
            index.stats().constructed_pairs
        );
        assert_eq!(stats.pair_index_entries, index.stats().entries);
        assert_eq!(
            stats.prefix_setup_group_additions,
            if arity == 3 { 0 } else { prefixes.len() as u64 }
        );
        assert_eq!(
            stats.prefix_setup_batches,
            if arity == 3 {
                0
            } else {
                prefixes.len().div_ceil(16) as u64
            }
        );
        assert_eq!(stats.residual_group_additions, stats.residual_candidates);
        assert!(stats.residual_candidates <= (targets.len() * prefixes.len()) as u64);
        assert!(stats.bitmap_positive_candidates <= stats.residual_candidates);
        assert!(stats.exact_index_lookups <= stats.bitmap_positive_candidates);
        assert!(stats.full_group_replays <= stats.suffix_witnesses_considered);
        assert_eq!(
            stats.hits,
            relations
                .iter()
                .filter(|relation| relation.is_some())
                .count() as u64
        );

        let mut native_workspace = index.workspace();
        for (&target, relation) in targets.iter().zip(relations) {
            let native = index
                .decompose(arity, target, &mut native_workspace)
                .unwrap();
            assert_eq!(relation.is_some(), native.is_some());
            if let Some(relation) = relation {
                assert_eq!(relation.arity(), arity as usize);
                assert!(base.check_multi_relation(Some(target), relation));
            }
        }
    }
}

fn split_three<const B: u32>(
    base: &FactorBase<B>,
    index: &PairIndex<B>,
    target: Point,
) -> Option<MultiSignedRelation> {
    let mut workspace = index.workspace();
    for i in 0..base.representatives().len() {
        for negative in [false, true] {
            let prefix = [SignedTerm { index: i, negative }];
            let (relation, stats) = index
                .decompose_with_fixed_prefix(target, &prefix, &mut workspace)
                .unwrap();
            assert_eq!(stats.fixed_terms, 1);
            assert_eq!(stats.prefix_group_additions, 1);
            assert_eq!(stats.residual_candidates, 1);
            assert_eq!(stats.index_lookups, 1);
            assert!(stats.full_group_replays <= 1);
            if relation.is_some() {
                return relation;
            }
        }
    }
    None
}

fn split_four<const B: u32>(
    base: &FactorBase<B>,
    index: &PairIndex<B>,
    target: Point,
) -> Option<MultiSignedRelation> {
    let mut workspace = index.workspace();
    let columns = base.representatives().len();
    for i in 0..columns {
        for negative_i in [false, true] {
            for j in i..columns {
                for negative_j in [false, true] {
                    if i == j && negative_i != negative_j {
                        continue;
                    }
                    let prefix = [
                        SignedTerm {
                            index: i,
                            negative: negative_i,
                        },
                        SignedTerm {
                            index: j,
                            negative: negative_j,
                        },
                    ];
                    let (relation, stats) = index
                        .decompose_with_fixed_prefix(target, &prefix, &mut workspace)
                        .unwrap();
                    assert_eq!(stats.fixed_terms, 2);
                    assert_eq!(stats.prefix_group_additions, 2);
                    assert_eq!(stats.residual_candidates, 1);
                    assert_eq!(stats.index_lookups, 1);
                    assert!(stats.full_group_replays <= 1);
                    if relation.is_some() {
                        return relation;
                    }
                }
            }
        }
    }
    None
}

#[test]
fn explicit_prefix_splits_match_native_m3_and_m4_over_every_p127_point() {
    let base = auxiliary_base();
    let index = PairIndex::new(&base, 1 << 16, 16).unwrap();
    for target in all_affine_points(base.curve()) {
        let mut native_workspace = index.workspace();
        let native_three = index.decompose(3, target, &mut native_workspace).unwrap();
        let split_three = split_three(&base, &index, target);
        assert_eq!(split_three.is_some(), native_three.is_some());
        if let Some(relation) = split_three {
            assert_eq!(relation.arity(), 3);
            assert!(base.check_multi_relation(Some(target), relation));
        }

        let mut native_workspace = index.workspace();
        let native_four = index.decompose(4, target, &mut native_workspace).unwrap();
        let split_four = split_four(&base, &index, target);
        assert_eq!(split_four.is_some(), native_four.is_some());
        if let Some(relation) = split_four {
            assert_eq!(relation.arity(), 4);
            assert!(base.check_multi_relation(Some(target), relation));
        }
    }
}

#[test]
fn fixed_prefix_rejects_invalid_assignments_and_foreign_workspace() {
    let base = auxiliary_base();
    let index = PairIndex::new(&base, 1 << 16, 16).unwrap();
    let target = all_affine_points(base.curve())[0];
    let mut workspace = index.workspace();
    assert!(index
        .decompose_with_fixed_prefix(target, &[], &mut workspace)
        .is_err());
    assert!(index
        .decompose_with_fixed_prefix(
            target,
            &[SignedTerm {
                index: base.representatives().len(),
                negative: false,
            }],
            &mut workspace,
        )
        .is_err());
    assert!(index
        .decompose_with_fixed_prefix(
            target,
            &[
                SignedTerm {
                    index: 0,
                    negative: false,
                },
                SignedTerm {
                    index: 0,
                    negative: true,
                },
            ],
            &mut workspace,
        )
        .is_err());

    let other = PairIndex::new(&base, 1 << 16, 16).unwrap();
    assert!(other
        .decompose_with_fixed_prefix(
            target,
            &[SignedTerm {
                index: 0,
                negative: false,
            }],
            &mut workspace,
        )
        .is_err());
}

#[test]
fn fixed_prefix_batch_rejects_invalid_panels_and_foreign_workspace() {
    let base = auxiliary_base();
    let index = PairIndex::new(&base, 1 << 16, 16).unwrap();
    let target = all_affine_points(base.curve())[0];
    let valid = FixedPrefix::one(SignedTerm {
        index: 0,
        negative: false,
    });
    let invalid_target = all_affine_points(Curve::<7>::new(2, 50).unwrap())[0];
    let mut workspace = index.workspace();

    assert!(index
        .decompose_targets_with_fixed_prefixes(&[], &[valid], &mut workspace)
        .is_err());
    assert!(index
        .decompose_targets_with_fixed_prefixes(&[target], &[], &mut workspace)
        .is_err());
    assert!(index
        .decompose_targets_with_fixed_prefixes(&[invalid_target], &[valid], &mut workspace)
        .is_err());
    assert!(index
        .decompose_targets_with_fixed_prefixes(
            &[target],
            &[FixedPrefix::one(SignedTerm {
                index: base.representatives().len(),
                negative: false,
            })],
            &mut workspace,
        )
        .is_err());
    assert!(index
        .decompose_targets_with_fixed_prefixes(
            &[target],
            &[FixedPrefix::two(
                SignedTerm {
                    index: 0,
                    negative: false,
                },
                SignedTerm {
                    index: 0,
                    negative: true,
                },
            )],
            &mut workspace,
        )
        .is_err());

    let other = PairIndex::new(&base, 1 << 16, 16).unwrap();
    assert!(other
        .decompose_targets_with_fixed_prefixes(&[target], &[valid], &mut workspace)
        .is_err());
}

#[test]
fn batched_prefixes_match_native_decomposition_across_structured_and_random_bases() {
    let curve = Curve::<7>::new(2, 51).unwrap();
    let generator = curve.point(3, 46).unwrap();
    let (random, _) = FactorBase::random_control(curve, 109, generator, 5, 701, 1 << 16).unwrap();
    check_batch(auxiliary_base());
    check_batch(FactorBase::multiplicative(curve, 18, 1, Backend::Scalar).unwrap());
    check_batch(FactorBase::torus(curve, 3, None, Backend::Scalar).unwrap());
    check_batch(random);
}

#[test]
fn mersenne31_batch_bitmap_prunes_without_losing_native_relations() {
    let curve = Curve::<31>::new(2, 14).unwrap();
    let roots: Vec<_> = (1..=128).collect();
    let base = FactorBase::without_maps(curve, &roots).unwrap();
    let index = PairIndex::new(&base, 1 << 18, 64).unwrap();
    assert!(!index.screen_bitmap().is_empty());
    let prefixes = one_term_prefixes(&base);
    let mut targets = Vec::new();
    let mut state = 0x6a09e667f3bcc909u64;
    while targets.len() < 64 {
        state = state
            .wrapping_mul(0x9e3779b97f4a7c15)
            .wrapping_add(0xbf58476d1ce4e5b9);
        if let Some(target) = curve.lift_x(state % curve.modulus()).unwrap() {
            targets.push(target);
        }
    }
    let mut batch_workspace = index.workspace();
    let (relations, stats) = index
        .decompose_targets_with_fixed_prefixes(&targets, &prefixes, &mut batch_workspace)
        .unwrap();
    assert!(stats.bitmap_positive_candidates < stats.residual_candidates / 4);
    assert!(stats.exact_index_lookups <= stats.bitmap_positive_candidates);

    let mut native_workspace = index.workspace();
    for (&target, relation) in targets.iter().zip(relations) {
        let native = index.decompose(3, target, &mut native_workspace).unwrap();
        assert_eq!(relation.is_some(), native.is_some());
        if let Some(relation) = relation {
            assert!(base.check_multi_relation(Some(target), relation));
        }
    }
}
