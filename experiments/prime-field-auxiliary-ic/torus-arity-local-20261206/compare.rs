use prime_field_auxiliary_ic::{
    Backend, Config, Curve, FactorBase, MultiSolveOutcome, PairIndex, Point, PreparedSolver,
    ToyHalfSumIndex,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs::{self, File},
    io::{BufWriter, Write},
    path::Path,
    time::Instant,
};

const NAMES: [&str; 4] = ["torus", "random", "rho", "bsgs"];

fn below(state: &mut u64, bound: u64) -> u64 {
    let threshold = bound.wrapping_neg() % bound;
    loop {
        *state = state.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = *state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        let draw = z ^ (z >> 31);
        if draw >= threshold {
            return draw % bound;
        }
    }
}

struct Seeds {
    p: u64,
    depth: u8,
    panel: usize,
    trial: usize,
    target: u64,
    walk: u64,
    random: u64,
    rho: u64,
}

fn seeds(path: &Path) -> Vec<Seeds> {
    fs::read_to_string(path)
        .unwrap()
        .lines()
        .skip(1)
        .map(|line| {
            let parts: Vec<_> = line.split(',').collect();
            assert_eq!(parts.len(), 8);
            let hex = |index: usize| u64::from_str_radix(parts[index], 16).unwrap();
            Seeds {
                p: parts[0].parse().unwrap(),
                depth: parts[1].parse().unwrap(),
                panel: parts[2].parse().unwrap(),
                trial: parts[3].parse().unwrap(),
                target: hex(4),
                walk: hex(5),
                random: hex(6),
                rho: hex(7),
            }
        })
        .collect()
}

fn fixture<const B: u32>() -> (Curve<B>, u64, Point) {
    let (b, order, gx, gy) = match B {
        13 => (15, 8167, 1, 384),
        17 => (21, 130699, 5, 31015),
        _ => unreachable!(),
    };
    let curve = Curve::<B>::new(2, b).unwrap();
    let generator = curve.point(gx, gy).unwrap();
    assert_eq!(
        libca::Group::ec_count_points(curve.modulus(), 2, b).unwrap(),
        order
    );
    assert!(curve.mul(Some(generator), order).unwrap().is_none());
    (curve, order, generator)
}

struct Trial<'a, const B: u32> {
    curve: Curve<B>,
    order: u64,
    generator: Point,
    target: Point,
    expected: u64,
    columns: usize,
    summands: u8,
    seeds: &'a Seeds,
}

struct Measured {
    base: u128,
    prep: u128,
    solve: u128,
    scalar: Option<u64>,
    status: String,
    queries_or_ops: u64,
    relations: usize,
    rank: usize,
    proof: String,
}

fn structured<const B: u32>(curve: Curve<B>, depth: u8) -> FactorBase<B> {
    FactorBase::torus_subgroup(curve, depth, None, Backend::Scalar).unwrap()
}

fn ic<const B: u32>(trial: &Trial<'_, B>, arm: usize) -> Measured {
    let timer = Instant::now();
    let base = match arm {
        0 => structured(trial.curve, trial.seeds.depth),
        1 => {
            FactorBase::random_control(
                trial.curve,
                trial.order,
                trial.generator,
                trial.columns,
                trial.seeds.random,
                100_000,
            )
            .unwrap()
            .0
        }
        _ => unreachable!(),
    };
    let base_ns = timer.elapsed().as_nanos();
    let solver = PreparedSolver::new(&base, trial.order, trial.generator).unwrap();
    let config = Config {
        seed: trial.seeds.walk,
        max_queries: 100_000,
        walk_lanes: 8,
        ..Config::default()
    };
    let (prep, search, outcome) = if trial.summands <= 4 {
        let index = PairIndex::new(&base, 1 << 18, 64).unwrap();
        let prep = timer.elapsed().as_nanos();
        let search = Instant::now();
        let outcome = solver
            .solve_multi_indexed(trial.summands, trial.target, &config, &index)
            .map(|(outcome, _)| outcome);
        (prep, search, outcome)
    } else {
        let index = ToyHalfSumIndex::build(&base, trial.summands, 1 << 18);
        let prep = timer.elapsed().as_nanos();
        let search = Instant::now();
        let outcome = index.and_then(|index| {
            solver.solve_multi_with_batch_decomposer(
                trial.summands,
                trial.target,
                &config,
                |m, points| index.decompose_batch(m, points),
            )
        });
        (prep, search, outcome)
    };
    let outcome = match outcome {
        Ok(outcome) => outcome,
        Err(prime_field_auxiliary_ic::Error::ResourceLimit(reason)) => {
            return Measured {
                base: base_ns,
                prep,
                solve: 0,
                scalar: None,
                status: format!("ResourceLimit({reason})"),
                queries_or_ops: 0,
                relations: 0,
                rank: 0,
                proof: format!("{:?}", base.representatives()),
            }
        }
        Err(error) => panic!("{error}"),
    };
    let (scalar, stats, stop) = match &outcome {
        MultiSolveOutcome::Solved { certificate, stats } => (Some(certificate.scalar), stats, None),
        MultiSolveOutcome::Exhausted { reason, stats } => (None, stats, Some(*reason)),
    };
    if let Some(k) = scalar {
        assert_eq!(
            trial.curve.mul(Some(trial.generator), k).unwrap(),
            Some(trial.target)
        );
    }
    let solve = search.elapsed().as_nanos();
    assert!(scalar.is_none() || scalar == Some(trial.expected));
    let coordinates: Vec<_> = base
        .representatives()
        .iter()
        .map(|p| p.coordinates())
        .collect();
    assert_eq!(coordinates.len(), trial.columns);
    let proof = match &outcome {
        MultiSolveOutcome::Solved { certificate, .. } => format!("{coordinates:?} {certificate:?}"),
        _ => format!("{coordinates:?}"),
    };
    Measured {
        base: base_ns,
        prep,
        solve,
        scalar,
        status: stop.map_or_else(|| "ok".into(), |why| format!("{why:?}")),
        queries_or_ops: stats.queries,
        relations: stats.relations,
        rank: stats.matrix_rank,
        proof,
    }
}

fn generic<const B: u32>(trial: &Trial<'_, B>, arm: usize) -> Measured {
    let time = Instant::now();
    let (a, b) = trial.curve.coefficients();
    let group = libca::Group::ec(trial.curve.modulus(), a, b, trial.order).unwrap();
    let params = libca::Options {
        threads: 1,
        seed: trial.seeds.rho.max(1),
        max_ops: 1_000_000,
        rho_negation_map: true,
        rho_max_table_entries: 1 << 20,
        solver: if arm == 2 {
            libca::Solver::Rho
        } else {
            libca::Solver::Bsgs
        },
        ..libca::Options::default()
    };
    let g = libca::Elem::ec(trial.generator.x(), trial.generator.y());
    let q = libca::Elem::ec(trial.target.x(), trial.target.y());
    let prep = time.elapsed().as_nanos();
    let time = Instant::now();
    let answer = group.dlog(&g, &q, &params);
    if let Ok((k, _)) = &answer {
        assert_eq!(
            trial.curve.mul(Some(trial.generator), *k).unwrap(),
            Some(trial.target)
        );
    }
    let solve = time.elapsed().as_nanos();
    let (scalar, status, ops) = match answer {
        Ok((k, stats)) => {
            assert_eq!(k, trial.expected);
            (Some(k), "ok".into(), stats.group_ops)
        }
        Err(error) => (None, format!("{error:?}"), 0),
    };
    Measured {
        base: 0,
        prep,
        solve,
        scalar,
        status,
        queries_or_ops: ops,
        relations: 0,
        rank: 0,
        proof: String::new(),
    }
}

fn run<const B: u32>(
    schedule: &[Seeds],
    rows: &mut BufWriter<File>,
    proofs: &mut BufWriter<File>,
    inputs: &mut BufWriter<File>,
) {
    let (curve, order, generator) = fixture::<B>();
    let p = curve.modulus();
    let (a, b) = curve.coefficients();
    fprintf_fixture(inputs, p, a, b, order, generator);
    let mut used_targets = BTreeSet::new();
    let mut shared_targets = BTreeMap::new();
    let mut widths = BTreeMap::new();
    for case in schedule.iter().filter(|s| s.p == p) {
        let columns = *widths
            .entry(case.depth)
            .or_insert_with(|| structured(curve, case.depth).representatives().len());
        assert!(columns > 0);
        let expected = *shared_targets
            .entry((case.panel, case.trial))
            .or_insert_with(|| {
                let mut target_state = case.target;
                loop {
                    let k = 1 + below(&mut target_state, order - 1);
                    if used_targets.insert(k) {
                        break k;
                    }
                }
            });
        let target = curve.mul(Some(generator), expected).unwrap().unwrap();
        let id = format!("{p}\t{}\t{}\t{}", case.depth, case.panel, case.trial);
        writeln!(
            inputs,
            "query\t{id}\t{}\t{}\t{expected}\t{columns}",
            target.x(),
            target.y()
        )
        .unwrap();
        for summands in 2..=9 {
            let trial = Trial {
                curve,
                order,
                generator,
                target,
                expected,
                columns,
                summands,
                seeds: case,
            };
            let base_offset = (B as usize
                + case.depth as usize
                + case.panel
                + case.trial
                + usize::from(summands))
                % NAMES.len();
            for repeat in 0..2 {
                let arm_order = (0..NAMES.len()).map(|i| {
                    let position = if repeat == 0 { i } else { NAMES.len() - 1 - i };
                    (position + base_offset) % NAMES.len()
                });
                for (position, arm) in arm_order.enumerate() {
                    let m = if arm <= 1 {
                        ic(&trial, arm)
                    } else {
                        generic(&trial, arm)
                    };
                    let arm = NAMES[arm];
                    let Measured {
                        prep,
                        base,
                        solve,
                        scalar,
                        status,
                        queries_or_ops,
                        relations,
                        rank,
                        proof,
                    } = m;
                    let scalar = scalar.map_or_else(String::new, |k| k.to_string());
                    writeln!(
                        rows,
                        "{id}\t{summands}\t{repeat}\t{position}\t{arm}\t{columns}\t{status}\t{scalar}\t{base}\t{prep}\t{solve}\t{queries_or_ops}\t{relations}\t{rank}"
                    ).unwrap();
                    writeln!(proofs, "{id}\t{summands}\t{repeat}\t{}\t{}", arm, proof).unwrap();
                }
            }
        }
    }
}

fn fprintf_fixture(out: &mut BufWriter<File>, p: u64, a: u64, b: u64, n: u64, g: Point) {
    writeln!(out, "fixture\t{p}\t{a}\t{b}\t{n}\t{}\t{}", g.x(), g.y()).unwrap();
}

fn main() {
    let args: Vec<_> = std::env::args_os().collect();
    let schedule = seeds(Path::new(&args[1]));
    let dir = Path::new(&args[2]);
    fs::create_dir(dir).unwrap();
    let out = |name| {
        BufWriter::new(
            File::options()
                .create_new(true)
                .write(true)
                .open(dir.join(name))
                .unwrap(),
        )
    };
    let mut rows = out("timing.tsv");
    let mut proofs = out("certificates.tsv");
    let mut inputs = out("fixtures.tsv");
    writeln!(rows,"p\tdepth\tpanel\ttrial\tsummands\trepeat\tposition\tarm\tcolumns\tstatus\tscalar\tbase_ns\tprep_ns\tsolve_ns\tqueries_or_ops\trelations\trank").unwrap();
    run::<13>(&schedule, &mut rows, &mut proofs, &mut inputs);
    run::<17>(&schedule, &mut rows, &mut proofs, &mut inputs);
    rows.flush().unwrap();
    proofs.flush().unwrap();
    inputs.flush().unwrap();
}
