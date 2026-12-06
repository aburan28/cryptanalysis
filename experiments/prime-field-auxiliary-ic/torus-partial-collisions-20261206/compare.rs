use prime_field_auxiliary_ic::{
    Config, CubicAction, Curve, MultiSolveOutcome, OrbitPairIndex, PartialCollisionStats, Point,
    PreparedSolver,
};
use std::{
    collections::{BTreeMap, BTreeSet, HashMap},
    fs::{self, File},
    io::{BufWriter, Write},
    path::Path,
    time::Instant,
};

const NAMES: [&str; 7] = [
    "partial",
    "partial-random",
    "index",
    "index-random",
    "rho",
    "bsgs",
    "orbit-bsgs",
];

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
    degree: u32,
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
                degree: parts[1].parse().unwrap(),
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

fn fixture<const B: u32>() -> (Curve<B>, u64, Point, u64, u64) {
    let (b, whole, order, gx, gy, omega, lambda) = match B {
        13 => (7, 8011, 8011, 1, 256, 90, 89),
        17 => (5, 130719, 43573, 107624, 23942, 21905, 24950),
        _ => unreachable!(),
    };
    let curve = Curve::<B>::new(0, b).unwrap();
    let generator = curve.point(gx, gy).unwrap();
    assert_eq!(
        libca::Group::ec_count_points(curve.modulus(), 0, b).unwrap(),
        whole
    );
    assert!(curve.mul(Some(generator), order).unwrap().is_none());
    (curve, order, generator, omega, lambda)
}

struct Trial<'a, const B: u32> {
    curve: Curve<B>,
    order: u64,
    generator: Point,
    target: Point,
    omega: u64,
    lambda: u64,
    expected: u64,
    columns: usize,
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
    pairs: usize,
    keys: usize,
    collision: PartialCollisionStats,
    rank: usize,
    proof: String,
}

fn action<const B: u32>(trial: &Trial<B>) -> CubicAction<B> {
    CubicAction::new(
        trial.curve,
        trial.order,
        trial.generator,
        trial.omega,
        trial.lambda,
    )
    .unwrap()
}

fn ic<const B: u32>(trial: &Trial<'_, B>, arm: usize) -> Measured {
    let timer = Instant::now();
    let action = action(trial);
    let base = if arm % 2 != 0 {
        action
            .random_base(trial.columns, trial.seeds.random, 4096)
            .unwrap()
    } else {
        action.torus_base(trial.seeds.degree).unwrap()
    };
    let base_ns = timer.elapsed().as_nanos();
    let solver = PreparedSolver::new(&base, trial.order, trial.generator).unwrap();
    let config = Config {
        seed: trial.seeds.walk,
        max_queries: 8192,
        walk_lanes: trial.columns / 3,
        ..Config::default()
    };
    let (setup, search, outcome, pairs, keys, collision) = if arm < 2 {
        let setup = timer.elapsed().as_nanos();
        let search = Instant::now();
        let (outcome, collision) = solver
            .solve_two_by_partial_collisions(trial.target, &config, action, 2048)
            .unwrap();
        (setup, search, outcome, 0, 0, collision)
    } else {
        let index = OrbitPairIndex::new(&base, action, 1 << 18).unwrap();
        let setup = timer.elapsed().as_nanos();
        let search = Instant::now();
        let outcome = solver
            .solve_two_with_orbit_index(trial.target, &config, &index)
            .unwrap();
        let (pairs, keys) = index.sizes();
        (
            setup,
            search,
            outcome,
            pairs,
            keys,
            PartialCollisionStats::default(),
        )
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
        prep: setup,
        solve,
        scalar,
        status: stop.map_or_else(|| "ok".into(), |why| format!("{why:?}")),
        queries_or_ops: stats.queries,
        relations: stats.relations,
        rank: stats.matrix_rank,
        pairs,
        keys,
        collision,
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
        solver: if arm == 4 {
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
        pairs: 0,
        keys: 0,
        collision: PartialCollisionStats::default(),
        proof: String::new(),
    }
}

fn orbit_bsgs<const B: u32>(trial: &Trial<B>) -> Measured {
    let timer = Instant::now();
    let action = action(trial);
    let curve = trial.curve;
    let order = trial.order;
    let m = ((order as f64 / 6.0).sqrt().ceil()) as u64;
    let stride = 2 * m + 1;
    let neg_stride = curve
        .negate(curve.mul(Some(trial.generator), stride).unwrap().unwrap())
        .unwrap();
    let mut table = HashMap::with_capacity(m as usize);
    let mut baby = Some(trial.generator);
    for i in 1..=m {
        let (key, rotation, negative) = action.normalize(baby.unwrap());
        table.entry(key).or_insert((i, rotation, negative));
        baby = curve.add(baby, Some(trial.generator)).unwrap();
    }
    let prep = timer.elapsed().as_nanos();
    let timer = Instant::now();
    let mut residual = Some(trial.target);
    let mut scalar = None;
    let mut operations = m;
    for j in 0..=order.div_ceil(stride) {
        if let Some(point) = residual {
            let (key, rotation, negative) = action.normalize(point);
            if let Some(&(i, old_rotation, old_negative)) = table.get(&key) {
                let orientation = action.eigenvalue_power((old_rotation + 3 - rotation) % 3);
                let baby_scalar = i * orientation % order;
                let baby_scalar = if negative ^ old_negative {
                    order - baby_scalar
                } else {
                    baby_scalar
                };
                scalar = Some((j * stride + baby_scalar) % order);
                break;
            }
        } else {
            scalar = Some(j * stride % order);
            break;
        }
        residual = curve.add(residual, Some(neg_stride)).unwrap();
        operations += 1;
    }
    assert_eq!(scalar, Some(trial.expected));
    assert_eq!(
        curve.mul(Some(trial.generator), scalar.unwrap()).unwrap(),
        Some(trial.target)
    );
    let solve = timer.elapsed().as_nanos();
    Measured {
        base: 0,
        prep,
        solve,
        scalar,
        status: "ok".to_owned(),
        queries_or_ops: operations,
        relations: 0,
        pairs: 0,
        keys: 0,
        collision: PartialCollisionStats::default(),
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
    let (curve, order, generator, omega, lambda) = fixture::<B>();
    let p = curve.modulus();
    let (a, b) = curve.coefficients();
    fprintf_fixture(inputs, p, a, b, order, generator);
    let mut used_targets = BTreeSet::new();
    let mut shared_targets = BTreeMap::new();
    let mut widths = BTreeMap::new();
    for case in schedule.iter().filter(|s| s.p == p) {
        let columns = *widths.entry(case.degree).or_insert_with(|| {
            CubicAction::new(curve, order, generator, omega, lambda)
                .unwrap()
                .torus_base(case.degree)
                .unwrap()
                .representatives()
                .len()
        });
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
        let id = format!("{p}\t{}\t{}\t{}", case.degree, case.panel, case.trial);
        writeln!(
            inputs,
            "query\t{id}\t{}\t{}\t{expected}\t{columns}",
            target.x(),
            target.y()
        )
        .unwrap();
        let trial = Trial {
            curve,
            order,
            generator,
            target,
            omega,
            lambda,
            expected,
            columns,
            seeds: case,
        };
        let base_offset =
            (B as usize + case.degree as usize + case.panel + case.trial + 3) % NAMES.len();
        for repeat in 0..2 {
            let arm_order = (0..NAMES.len()).map(|i| {
                let position = if repeat == 0 { i } else { NAMES.len() - 1 - i };
                (position + base_offset) % NAMES.len()
            });
            for (position, arm) in arm_order.enumerate() {
                let m = match arm {
                    0..=3 => ic(&trial, arm),
                    4 | 5 => generic(&trial, arm),
                    6 => orbit_bsgs(&trial),
                    _ => unreachable!(),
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
                    pairs,
                    keys,
                    collision,
                    proof,
                } = m;
                let scalar = scalar.map_or_else(String::new, |k| k.to_string());
                let PartialCollisionStats {
                    probes,
                    identities,
                    retained,
                    discarded,
                    direct_collisions,
                    assembled_rows,
                } = collision;
                writeln!(
                    rows,
                    "{id}\t{repeat}\t{position}\t{arm}\t{columns}\t{status}\t{scalar}\t{base}\t{prep}\t{solve}\t{queries_or_ops}\t{relations}\t{rank}\t{pairs}\t{keys}\t{probes}\t{identities}\t{retained}\t{discarded}\t{direct_collisions}\t{assembled_rows}"
                ).unwrap();
                writeln!(proofs, "{id}\t{repeat}\t{}\t{}", arm, proof).unwrap();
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
    writeln!(rows,"p\tdegree\tpanel\ttrial\trepeat\tposition\tarm\tcolumns\tstatus\tscalar\tbase_ns\tprep_ns\tsolve_ns\tqueries_or_ops\trelations\trank\tpairs\tkeys\tprobes\tidentities\tretained\tdiscarded\tdirect_collisions\tassembled_rows").unwrap();
    run::<13>(&schedule, &mut rows, &mut proofs, &mut inputs);
    run::<17>(&schedule, &mut rows, &mut proofs, &mut inputs);
    rows.flush().unwrap();
    proofs.flush().unwrap();
    inputs.flush().unwrap();
}
