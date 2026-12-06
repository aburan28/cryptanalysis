use prime_field_auxiliary_ic::{
    Config, CubicTorusBase, Curve, FactorBase, MultiSolveOutcome, PairIndex, Point, PreparedSolver,
    ThreeResiduals,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs::{self, File},
    io::{BufWriter, Write},
    path::Path,
    time::Instant,
};

const NAMES: [&str; 6] = ["orbit", "paired", "ordinary", "random", "rho", "bsgs"];
const SCAN_POINTS: usize = 64;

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
    scan: u64,
}

fn seeds(path: &Path) -> Vec<Seeds> {
    fs::read_to_string(path)
        .unwrap()
        .lines()
        .skip(1)
        .map(|line| {
            let parts: Vec<_> = line.split(',').collect();
            assert_eq!(parts.len(), 9);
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
                scan: hex(8),
            }
        })
        .collect()
}

fn fixture<const B: u32>() -> (Curve<B>, u64, Point) {
    let (b, order, gx, gy) = match B {
        13 => (3, 8221, 1, 1),
        17 => (38, 130639, 1, 6),
        _ => unreachable!(),
    };
    let a = (1u64 << B) - 4;
    let curve = Curve::<B>::new(a, b).unwrap();
    let generator = curve.point(gx, gy).unwrap();
    assert_eq!(
        libca::Group::ec_count_points(curve.modulus(), a, b).unwrap(),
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
    seeds: usize,
    rank: usize,
    proof: String,
}

fn ic<const B: u32>(trial: &Trial<'_, B>, arm: usize) -> Measured {
    let timer = Instant::now();
    let (base, seed_rows) = match arm {
        0..=2 => {
            let cube = CubicTorusBase::build(trial.curve, trial.seeds.degree, true).unwrap();
            (cube.base, cube.seed_rows)
        }
        3 => (
            FactorBase::random_control(
                trial.curve,
                trial.order,
                trial.generator,
                trial.columns,
                trial.seeds.random,
                100_000,
            )
            .unwrap()
            .0,
            Vec::new(),
        ),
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
    let index = prepared_index(&base, &seed_rows, arm);
    let prep = timer.elapsed().as_nanos();
    let search = Instant::now();
    let (outcome, _) = solver
        .solve_multi_indexed_seeded(3, trial.target, &config, &index, &seed_rows)
        .unwrap();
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
        seeds: seed_rows.len(),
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
        seeds: 0,
        proof: String::new(),
    }
}

fn prepared_index<const B: u32>(
    base: &FactorBase<B>,
    rows: &[prime_field_auxiliary_ic::MultiRelation],
    arm: usize,
) -> PairIndex<B> {
    let index = PairIndex::new(base, 1 << 18, 64).unwrap();
    match arm {
        0 => index
            .with_three_residuals(ThreeResiduals::Cubic(rows))
            .unwrap(),
        1 | 3 => index.with_three_residuals(ThreeResiduals::PairedX).unwrap(),
        2 => index,
        _ => unreachable!(),
    }
}

fn scan<const B: u32>(
    id: &str,
    trial: &Trial<B>,
    scans: &mut BufWriter<File>,
    scan_proofs: &mut BufWriter<File>,
) {
    let cube = CubicTorusBase::build(trial.curve, trial.seeds.degree, true).unwrap();
    let mut stream = trial.seeds.scan;
    let targets: Vec<_> = (0..SCAN_POINTS)
        .map(|_| {
            trial
                .curve
                .mul(
                    Some(trial.generator),
                    1 + below(&mut stream, trial.order - 1),
                )
                .unwrap()
                .unwrap()
        })
        .collect();
    let offset = (trial.seeds.panel + trial.seeds.trial) % 3;
    let mut expected = None;
    for repeat in 0..2 {
        for pos in 0..3 {
            let arm = (offset + if repeat == 0 { pos } else { 2 - pos }) % 3;
            let index = prepared_index(&cube.base, &cube.seed_rows, arm);
            let mut work = index.workspace();
            let mut output = Vec::with_capacity(targets.len());
            let timer = Instant::now();
            for &point in &targets {
                output.push(index.decompose(3, point, &mut work).unwrap());
            }
            let elapsed = timer.elapsed().as_nanos();
            let stats = work.stats();
            writeln!(
                scans,
                "{id}\t{repeat}\t{}\t{elapsed}\t{}\t{}\t{}",
                NAMES[arm], stats.generated_candidates, stats.lookups, stats.hits,
            )
            .unwrap();
            if let Some(want) = &expected {
                assert_eq!(&output, want);
            } else {
                writeln!(scan_proofs, "{id}\t{targets:?}\t{output:?}").unwrap();
                expected = Some(output);
            }
        }
    }
}

fn run<const B: u32>(
    schedule: &[Seeds],
    rows: &mut BufWriter<File>,
    proofs: &mut BufWriter<File>,
    inputs: &mut BufWriter<File>,
    scans: &mut BufWriter<File>,
    scan_proofs: &mut BufWriter<File>,
) {
    let (curve, order, generator) = fixture::<B>();
    let p = curve.modulus();
    let (a, b) = curve.coefficients();
    fprintf_fixture(inputs, p, a, b, order, generator);
    let mut used_targets = BTreeSet::new();
    let mut shared_targets = BTreeMap::new();
    let mut widths = BTreeMap::new();
    for case in schedule.iter().filter(|s| s.p == p) {
        let columns = *widths.entry(case.degree).or_insert_with(|| {
            CubicTorusBase::build(curve, case.degree, false)
                .unwrap()
                .base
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
            expected,
            columns,
            seeds: case,
        };
        let base_offset =
            (B as usize + case.degree as usize + case.panel + case.trial + 3) % NAMES.len();
        let mut expected = None;
        for repeat in 0..2 {
            let arm_order = (0..NAMES.len()).map(|i| {
                let position = if repeat == 0 { i } else { NAMES.len() - 1 - i };
                (position + base_offset) % NAMES.len()
            });
            for (position, arm) in arm_order.enumerate() {
                let m = if arm <= 3 {
                    ic(&trial, arm)
                } else {
                    generic(&trial, arm)
                };
                if arm < 3 {
                    if let Some(want) = &expected {
                        assert_eq!(&m.proof, want);
                    } else {
                        expected = Some(m.proof.clone());
                    }
                }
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
                    seeds,
                    proof,
                } = m;
                let scalar = scalar.map_or_else(String::new, |k| k.to_string());
                writeln!(
                    rows,
                    "{id}\t{repeat}\t{position}\t{arm}\t{columns}\t{status}\t{scalar}\t{base}\t{prep}\t{solve}\t{queries_or_ops}\t{relations}\t{rank}\t{seeds}"
                ).unwrap();
                writeln!(proofs, "{id}\t{repeat}\t{}\t{}", arm, proof).unwrap();
            }
        }
        scan(&id, &trial, scans, scan_proofs);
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
    writeln!(rows,"p\tdegree\tpanel\ttrial\trepeat\tposition\tarm\tcolumns\tstatus\tscalar\tbase_ns\tprep_ns\tsolve_ns\tqueries_or_ops\trelations\trank\tseeds").unwrap();
    let mut scans = out("scans.tsv");
    let mut scan_proofs = out("scan-witnesses.tsv");
    writeln!(
        scans,
        "p\tdegree\tpanel\ttrial\trepeat\tarm\telapsed_ns\tcandidates\tlookups\thits"
    )
    .unwrap();
    run::<13>(
        &schedule,
        &mut rows,
        &mut proofs,
        &mut inputs,
        &mut scans,
        &mut scan_proofs,
    );
    run::<17>(
        &schedule,
        &mut rows,
        &mut proofs,
        &mut inputs,
        &mut scans,
        &mut scan_proofs,
    );
    scans.flush().unwrap();
    scan_proofs.flush().unwrap();
    rows.flush().unwrap();
    proofs.flush().unwrap();
    inputs.flush().unwrap();
}
