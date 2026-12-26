use cryptanalysis_suite::cryptanalysis::ec_index_calculus_curves::CurveKind;
use cryptanalysis_suite::cryptanalysis::prime_orbit_index_calculus::{
    auto_orbits, generate_instance, run_known_answer, solve_logs, OrbitFactorBase, OrbitIcOptions,
    ScaledShape,
};
use serde_json::json;
use sha2::{Digest, Sha256};
use std::time::Instant;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() != 5 {
        eprintln!("usage: prime_orbit_relation_filter KIND BITS SEED FULL|LP LABEL");
        std::process::exit(2);
    }
    let kind = match args[0].as_str() {
        "generic" => CurveKind::Generic,
        "j0" => CurveKind::J0,
        "j1728" => CurveKind::J1728,
        _ => return Err(format!("unknown curve kind {}", args[0]).into()),
    };
    let bits: u32 = args[1].parse()?;
    let seed: u64 = args[2].parse()?;
    let large_primes = match args[3].as_str() {
        "full" => false,
        "lp" | "large-prime" => true,
        _ => return Err(format!("unknown relation mode {}", args[3]).into()),
    };
    let inst = generate_instance(ScaledShape::of_kind(kind), bits, None, seed)?;
    let c = &inst.curve;
    let orbits = auto_orbits(c, 2.0);
    let opts = OrbitIcOptions {
        orbits,
        large_primes,
        learn: false,
        skip_rho: true,
        seed,
        ..OrbitIcOptions::default()
    };

    let begin = Instant::now();
    let fb = OrbitFactorBase::select(c, orbits, seed);
    let (db, logs) = solve_logs(c, &fb, &opts);
    let relation_wall_s = begin.elapsed().as_secs_f64();
    let certified_logs = db
        .base
        .reps
        .iter()
        .zip(&db.logs)
        .filter(|(p, log)| c.mul_g(**log) == **p)
        .count();
    let mut digest = Sha256::new();
    for (p, log) in db.base.reps.iter().zip(&db.logs) {
        digest.update(p.x.to_le_bytes());
        digest.update(p.y.to_le_bytes());
        digest.update(log.to_le_bytes());
    }

    let targets = inst.targets(2, seed ^ 0x9e37_79b9_7f4a_7c15);
    let points: Vec<_> = targets.iter().map(|&(_, q)| q).collect();
    let e2e_begin = Instant::now();
    let e2e = run_known_answer(c, &points, &opts);
    let e2e_wall_s = e2e_begin.elapsed().as_secs_f64();
    let recovered: Vec<_> = e2e.descents.iter().map(|d| d.recovered).collect();
    let expected: Vec<_> = targets.iter().map(|&(k, _)| k).collect();
    let e2e_ok = e2e.descents_verified() == targets.len()
        && recovered
            .iter()
            .zip(&expected)
            .all(|(got, want)| *got == Some(*want));
    let params = c.params("prime-orbit-relation-filter");

    println!(
        "{}",
        serde_json::to_string(&json!({
            "schema": "prime-orbit-relation-filter-run/v1",
            "label": args[4],
            "kind": kind.as_str(),
            "bits": bits,
            "seed": seed,
            "mode": if large_primes { "large-prime" } else { "full" },
            "curve": {
                "p": params.p.to_string(),
                "a": params.a.to_string(),
                "b": params.b.to_string(),
                "r": c.r,
            },
            "orbits": orbits,
            "relation_wall_s": relation_wall_s,
            "e2e_wall_s": e2e_wall_s,
            "database_sha256": format!("{:x}", digest.finalize()),
            "certified_database_logs": certified_logs,
            "database_logs": db.logs.len(),
            "logs": {
                "points": logs.points,
                "factor_base_draws": logs.factor_base_draws,
                "trials": logs.trials,
                "relations": logs.relations,
                "rejected_relations": logs.rejected_relations,
                "full_relations": logs.full_relations,
                "combined_relations": logs.combined_relations,
                "distinct_large_primes": logs.distinct_large_primes,
                "known_large_primes": logs.known_large_primes,
                "collection_rounds": logs.collection_rounds,
                "walk_restarts": logs.walk_restarts,
                "oracle_ops": logs.oracle_ops,
                "probe_ops": logs.probe_ops,
                "components": logs.system.components,
                "determined_components": logs.system.determined_components,
                "inconsistent_components": logs.system.inconsistent_components,
                "rank": logs.system.rank,
                "solved_columns": logs.system.solved_columns,
                "certified_columns": logs.certified_columns,
                "uncertified_columns": logs.uncertified_columns,
            },
            "e2e": {
                "ok": e2e_ok,
                "expected": expected,
                "recovered": recovered,
                "verified": e2e.descents_verified(),
                "targets": targets.len(),
            }
        }))?
    );
    if !e2e_ok || certified_logs != db.logs.len() || logs.rejected_relations != 0 {
        std::process::exit(1);
    }
    Ok(())
}
