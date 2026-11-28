use prime_field_auxiliary_ic::{
    Config, Curve, FactorBase, MultiRelation, MultiSignedRelation, PairIndex, PreparedSolver,
    SignedRelation,
};

#[test]
fn indexed_seed_rows_are_checked_and_counted() {
    let curve = Curve::<31>::new(2, 14).unwrap();
    let generator = curve.point(1, 814_455_902).unwrap();
    let (first, shifted) = (1000..1100)
        .find_map(|x| {
            let first = curve.lift_x(x).unwrap()?;
            let shifted = curve
                .add(Some(generator), Some(curve.negate(first).unwrap()))
                .unwrap()?;
            (first.x() != shifted.x()).then_some((first, shifted))
        })
        .unwrap();
    let base = FactorBase::without_maps(curve, &[first.x(), shifted.x()]).unwrap();
    let points = base.representatives();
    let i = points.iter().position(|p| p.x() == first.x()).unwrap();
    let j = points.iter().position(|p| p.x() == shifted.x()).unwrap();
    let row = MultiRelation {
        a: 1,
        b: 0,
        decomposition: MultiSignedRelation::from_pair(SignedRelation {
            i,
            j,
            negative_i: false,
            negative_j: points[j] != shifted,
        }),
    };
    let solver = PreparedSolver::new(&base, 2_147_505_293, generator).unwrap();
    let index = PairIndex::new(&base, 4, 64).unwrap();
    let config = Config {
        max_queries: 1,
        ..Config::default()
    };
    let (outcome, _) = solver
        .solve_multi_indexed_seeded(2, generator, &config, &index, &[row])
        .unwrap();
    assert!(outcome.stats().relations >= 1);
    assert!(outcome.stats().matrix_rank >= 1);

    let wrong_coefficient = MultiRelation { a: 2, ..row };
    assert!(solver
        .solve_multi_indexed_seeded(2, generator, &config, &index, &[wrong_coefficient])
        .is_err());
    let target_dependent = MultiRelation { b: 1, ..row };
    assert!(solver
        .solve_multi_indexed_seeded(2, generator, &config, &index, &[target_dependent])
        .is_err());
    assert!(solver
        .solve_multi_indexed_seeded(2, generator, &config, &index, &[row, row])
        .is_err());
}
