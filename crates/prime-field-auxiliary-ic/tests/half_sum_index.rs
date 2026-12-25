use prime_field_auxiliary_ic::{
    verify_multi_certificate, Backend, Config, Curve, Error, FactorBase, MultiSolveOutcome, Point,
    PreparedSolver, ToyHalfSumIndex,
};
use std::collections::HashSet;

fn exact_support(base: &FactorBase<7>, arity: u8) -> HashSet<Point> {
    let curve = base.curve();
    let mut support = HashSet::new();
    let points = base.representatives();
    assert_eq!(points.len(), 3);
    let arity = i64::from(arity);
    for a in -arity..=arity {
        for b in -arity..=arity {
            for c in -arity..=arity {
                if a.abs() + b.abs() + c.abs() != arity {
                    continue;
                }
                let sum = [a, b, c]
                    .into_iter()
                    .zip(points)
                    .fold(None, |sum, (n, &p)| {
                        let p = if n < 0 { curve.negate(p).unwrap() } else { p };
                        let term = curve.mul(Some(p), n.unsigned_abs()).unwrap();
                        curve.add(sum, term).unwrap()
                    });
                support.extend(sum);
            }
        }
    }
    support
}

#[test]
fn all_affine_queries_match_signed_coefficient_enumeration() {
    // These columns include rational 2-torsion and produce colliding half sums.
    let curve = Curve::<7>::new(0, 1).unwrap();
    let roots: Vec<_> = (0..127)
        .filter(|&x| curve.lift_x(x).unwrap().is_some())
        .take(2)
        .chain([126])
        .collect();
    let base = FactorBase::without_maps(curve, &roots).unwrap();
    assert!(base.representatives().iter().any(|point| point.y() == 0));
    let mut targets = vec![None];
    for x in 0..127 {
        if let Some(point) = curve.lift_x(x).unwrap() {
            targets.push(Some(point));
            targets.push(Some(curve.negate(point).unwrap()));
        }
    }
    for arity in 5..=9 {
        let support = exact_support(&base, arity);
        let index = ToyHalfSumIndex::build(&base, arity, 1024).unwrap();
        let decompositions = index.decompose_batch(arity, &targets).unwrap();
        for (target, row) in targets.iter().zip(decompositions) {
            assert_eq!(row.is_some(), target.is_some_and(|p| support.contains(&p)));
            if let Some(row) = row {
                assert_eq!(row.arity(), usize::from(arity));
                assert!(base.check_multi_relation(*target, row));
                assert!(row
                    .summands()
                    .windows(2)
                    .all(|pair| { pair[0].index < pair[1].index || pair[0] == pair[1] }));
            }
        }
    }
}

#[test]
fn torus_rows_recover_and_replay_at_every_extended_arity() {
    let curve = Curve::<13>::new(2, 15).unwrap();
    let generator = curve.point(1, 384).unwrap();
    let target = curve.mul(Some(generator), 1909).unwrap().unwrap();
    let base = FactorBase::torus_subgroup(curve, 4, None, Backend::Scalar).unwrap();
    let prepared = PreparedSolver::new(&base, 8167, generator).unwrap();
    let config = Config {
        seed: 2147,
        max_queries: 20_000,
        walk_lanes: 8,
        ..Config::default()
    };
    assert!(matches!(
        ToyHalfSumIndex::build(&base, 9, 1),
        Err(Error::ResourceLimit(_))
    ));
    assert!(ToyHalfSumIndex::build(&base, 4, 8192).is_err());
    for arity in 5..=9 {
        let index = ToyHalfSumIndex::build(&base, arity, 8192).unwrap();
        assert!(index.decompose_batch(arity + 1, &[Some(target)]).is_err());
        let outcome = prepared
            .solve_multi_with_batch_decomposer(arity, target, &config, |m, batch| {
                index.decompose_batch(m, batch)
            })
            .unwrap();
        let MultiSolveOutcome::Solved { certificate, .. } = outcome else {
            panic!("m={arity}: {outcome:?}");
        };
        assert_eq!(certificate.summands, arity);
        assert_eq!(certificate.scalar, 1909);
        verify_multi_certificate(&base, &certificate).unwrap();
        assert_eq!(
            prepared
                .recover_from_multi_relations(arity, target, &certificate.relations, 8192)
                .unwrap(),
            Some(certificate)
        );
    }
}
