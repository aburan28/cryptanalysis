use prime_field_auxiliary_ic::{
    verify_orbit_certificate, Config, CubicAction, Curve, FactorBase, MultiSolveOutcome,
    OrbitPairIndex, PairIndex, PreparedSolver,
};

#[test]
fn folded_pairs_cover_the_full_subgroup_and_each_witness_replays() {
    let curve = Curve::<13>::new(0, 7).unwrap();
    let g = curve.point(1, 256).unwrap();
    let action = CubicAction::new(curve, 8011, g, 90, 89).unwrap();
    let torus = action.torus_base(42).unwrap();
    let random = action
        .random_base(torus.representatives().len(), 71, 4096)
        .unwrap();
    for base in [torus, random] {
        let start = PairIndex::new(&base, 4096, 64).unwrap();
        let folded = OrbitPairIndex::new(&base, action, 4096).unwrap();
        assert_eq!(
            3 * folded.sizes().0,
            start.stats().constructed_pairs as usize
        );
        let mut work = start.workspace();
        let mut next = Some(g);
        let mut hits = 0;
        for _ in 1..8011 {
            let target = next.unwrap();
            let ordinary = start.decompose(2, target, &mut work).unwrap();
            let result = folded.decompose(target).unwrap();
            assert_eq!(ordinary.is_some(), result.is_some());
            if let Some(witness) = result {
                assert!(base.check_multi_relation(Some(target), witness));
                hits += 1;
            }
            next = curve.add(next, Some(g)).unwrap();
        }
        assert!(next.is_none() && hits > 0);
    }
}

#[test]
fn column_folding_recovers_and_rejects_corrupted_certificates() {
    let curve = Curve::<17>::new(0, 5).unwrap();
    let g = curve.point(107624, 23942).unwrap();
    let action = CubicAction::new(curve, 43573, g, 21905, 24950).unwrap();
    assert!(CubicAction::new(curve, 43573, g, 21905, 2).is_err());
    let base = action.torus_base(102).unwrap();
    let solver = PreparedSolver::new(&base, 43573, g).unwrap();
    let index = OrbitPairIndex::new(&base, action, 1 << 18).unwrap();
    let target = curve.mul(Some(g), 2021).unwrap().unwrap();
    let config = Config {
        seed: 76,
        max_queries: 10_000,
        walk_lanes: 8,
        ..Config::default()
    };
    let MultiSolveOutcome::Solved { certificate, stats } = solver
        .solve_two_with_orbit_index(target, &config, &index)
        .unwrap()
    else {
        panic!("folded solver exhausted its toy budget");
    };
    assert_eq!(certificate.scalar, 2021);
    assert!(stats.matrix_rank <= base.representatives().len() / 3);
    verify_orbit_certificate(&base, &index, &certificate).unwrap();

    let mut tampered = certificate.clone();
    tampered.scalar += 1;
    assert!(verify_orbit_certificate(&base, &index, &tampered).is_err());

    let incomplete = FactorBase::without_maps(curve, &[base.representatives()[0].x()]).unwrap();
    assert!(OrbitPairIndex::new(&incomplete, action, 1 << 18).is_err());
    assert!(OrbitPairIndex::new(&base, action, 0).is_err());
}
