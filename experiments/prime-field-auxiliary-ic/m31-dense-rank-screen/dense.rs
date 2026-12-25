use prime_field_auxiliary_ic::{
    verify_multi_certificate, Config, Curve, FactorBase, MultiSolveOutcome, PairIndex,
    PreparedSolver,
};
use std::time::{Duration, Instant};

fn main() {
    let args: Vec<_> = std::env::args().collect();
    assert_eq!(args.len(), 3, "usage: dense WIDTH SEED");
    let width: usize = args[1].parse().unwrap();
    assert!([195, 384, 512, 768, 1024].contains(&width));
    let seed: u64 = args[2].parse().unwrap();
    let started = Instant::now();
    let curve = Curve::<31>::new(2, 14).unwrap();
    let g = curve.point(1, 814_455_902).unwrap();
    let q = curve.point(1_767_503_692, 244_402_461).unwrap();
    let roots: Vec<_> = (0..curve.modulus())
        .filter(|&x| curve.lift_x(x).unwrap().is_some())
        .take(width)
        .collect();
    let base = FactorBase::without_maps(curve, &roots).unwrap();
    let prepared = PreparedSolver::new(&base, 2_147_505_293, g).unwrap();
    let index = PairIndex::new(&base, 4_194_304, 16_384).unwrap();
    let entries = index.stats().entries;
    let setup_ns = started.elapsed().as_nanos();
    let config = Config {
        seed,
        max_queries: 100_000,
        walk_lanes: 64,
        max_duration: Some(Duration::from_secs(12)),
        ..Config::default()
    };
    let (outcome, probe) = prepared.solve_multi_indexed(4, q, &config, &index).unwrap();
    match outcome {
        MultiSolveOutcome::Solved { certificate, stats } => {
            verify_multi_certificate(&base, &certificate).unwrap();
            assert_eq!(curve.mul(Some(g), certificate.scalar).unwrap(), Some(q));
            println!("{{\"width\":{width},\"seed\":{seed},\"status\":\"solved\",\"scalar\":{},\"queries\":{},\"relations\":{},\"rank\":{},\"entries\":{entries},\"lookups\":{},\"setup_ns\":{setup_ns},\"total_ns\":{}}}", certificate.scalar, stats.queries, stats.relations, stats.matrix_rank, probe.lookups, started.elapsed().as_nanos());
        }
        MultiSolveOutcome::Exhausted { reason, stats } => {
            println!("{{\"width\":{width},\"seed\":{seed},\"status\":\"exhausted\",\"reason\":\"{reason:?}\",\"queries\":{},\"relations\":{},\"rank\":{},\"entries\":{entries},\"lookups\":{},\"setup_ns\":{setup_ns},\"total_ns\":{}}}", stats.queries, stats.relations, stats.matrix_rank, probe.lookups, started.elapsed().as_nanos());
        }
    }
}
