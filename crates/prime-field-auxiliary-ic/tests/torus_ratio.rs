use prime_field_auxiliary_ic::{
    verify_ratio_certificate, Config, CubicAction, Curve, FactorBase, MultiSolveOutcome,
    OrbitPairIndex, PreparedSolver, TorusRatioOracle,
};

#[test]
fn implicit_pairs_cover_every_indexed_target_and_replay_the_signs() {
    let curve = Curve::<13>::new(0, 7).unwrap();
    let g = curve.point(1, 256).unwrap();
    let action = CubicAction::new(curve, 8011, g, 90, 89).unwrap();
    for degree in [21, 42, 126] {
        let base = action.torus_base(degree).unwrap();
        let index = OrbitPairIndex::new(&base, action, 32_768).unwrap();
        let oracle = TorusRatioOracle::new(&base, action, degree).unwrap();
        assert!(oracle.ratio_count() <= degree as usize / 2 + 1);
        let mut next = Some(g);
        let mut hits = 0;
        for _ in 1..8011 {
            let target = next.unwrap();
            let result = oracle.decompose(target).unwrap();
            assert_eq!(result.is_some(), index.decompose(target).unwrap().is_some());
            if let Some(row) = result {
                assert!(base.check_multi_relation(Some(target), row));
                hits += 1;
            }
            next = curve.add(next, Some(g)).unwrap();
        }
        assert!(next.is_none() && hits > 0);
    }
}

#[test]
fn implicit_recovery_replays_and_rejects_incompatible_bases() {
    let curve = Curve::<13>::new(0, 7).unwrap();
    let g = curve.point(1, 256).unwrap();
    let action = CubicAction::new(curve, 8011, g, 90, 89).unwrap();
    let base = action.torus_base(42).unwrap();
    assert!(TorusRatioOracle::new(&base, action, 5).is_err());
    assert!(TorusRatioOracle::new(&base, action, 3).is_err());
    let broken = FactorBase::without_maps(curve, &[1]).unwrap();
    assert!(TorusRatioOracle::new(&broken, action, 42).is_err());
    let oracle = TorusRatioOracle::new(&base, action, 42).unwrap();
    let solver = PreparedSolver::new(&base, 8011, g).unwrap();
    let target = curve.mul(Some(g), 2021).unwrap().unwrap();
    let config = Config {
        seed: 76,
        max_queries: 10_000,
        walk_lanes: 4,
        ..Config::default()
    };
    for result in [
        solver.solve_two_with_ratio_oracle(target, &config, &oracle),
        solver.solve_two_by_orbit_scan(target, &config, action),
    ] {
        let MultiSolveOutcome::Solved {
            mut certificate, ..
        } = result.unwrap()
        else {
            panic!("table-free route exhausted its toy budget");
        };
        assert_eq!(certificate.scalar, 2021);
        verify_ratio_certificate(&base, &oracle, &certificate).unwrap();
        certificate.scalar += 1;
        assert!(verify_ratio_certificate(&base, &oracle, &certificate).is_err());
    }
}
