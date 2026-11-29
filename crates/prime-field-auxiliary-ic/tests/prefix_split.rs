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
