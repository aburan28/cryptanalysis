use prime_field_auxiliary_ic::{
    verify_partial_collision_certificate, Config, CubicAction, Curve, MultiSolveOutcome,
    PreparedSolver,
};

#[test]
fn table_free_partials_replay_folded_relations_on_both_bases() {
    let curve = Curve::<13>::new(0, 7).unwrap();
    let g = curve.point(1, 256).unwrap();
    let action = CubicAction::new(curve, 8011, g, 90, 89).unwrap();
    let torus = action.torus_base(42).unwrap();
    let random = action
        .random_base(torus.representatives().len(), 71, 4096)
        .unwrap();
    let config = Config {
        seed: 283,
        max_queries: 16_000,
        walk_lanes: 4,
        ..Config::default()
    };
    for base in [&torus, &random] {
        let solver = PreparedSolver::new(base, 8011, g).unwrap();
        for scalar in [23, 765, 2031, 8003] {
            let target = curve.mul(Some(g), scalar).unwrap().unwrap();
            let (result, counters) = solver
                .solve_two_by_partial_collisions(target, &config, action, 512)
                .unwrap();
            let MultiSolveOutcome::Solved {
                mut certificate,
                stats,
            } = result
            else {
                panic!("partial collision budget exhausted: {counters:?}");
            };
            assert_eq!(certificate.scalar, scalar);
            assert_eq!(stats.queries, counters.probes + counters.identities);
            assert!(counters.assembled_rows >= stats.relations as u64);
            assert!(counters.retained <= 512);
            verify_partial_collision_certificate(base, action, &certificate).unwrap();
            certificate.scalar += 1;
            assert!(verify_partial_collision_certificate(base, action, &certificate).is_err());
        }
    }
}

#[test]
fn retains_only_the_configured_number_of_partials() {
    let curve = Curve::<13>::new(0, 7).unwrap();
    let g = curve.point(1, 256).unwrap();
    let action = CubicAction::new(curve, 8011, g, 90, 89).unwrap();
    let base = action.torus_base(42).unwrap();
    let solver = PreparedSolver::new(&base, 8011, g).unwrap();
    let target = curve.mul(Some(g), 297).unwrap().unwrap();
    let config = Config {
        seed: 17,
        max_queries: 24,
        walk_lanes: 4,
        ..Config::default()
    };
    let (outcome, stats) = solver
        .solve_two_by_partial_collisions(target, &config, action, 1)
        .unwrap();
    assert_eq!(outcome.stats().queries, stats.probes + stats.identities);
    assert_eq!(stats.retained, 1);
    assert!(stats.discarded > 0);
    assert!(solver
        .solve_two_by_partial_collisions(target, &config, action, 0)
        .is_err());
}
