//! The frozen panel driver (`PROTOCOL.md` section 4).

use crate::ec::{self, Curve, Point};
use crate::field::Fp;
use crate::hash::{hex, unhex, SplitMix64};
use crate::json::J;
use crate::poly;
use crate::symbolic;
use crate::tower::{self, FactorBase, Kind};
use std::collections::BTreeMap;
use std::io::Write;

pub const ROOT_HEX: &str = "5be2ffb044aff8e0beedaefa15c5121a2690038b5ca281cdd1425aa0d2600327";
pub const M_PANEL: [usize; 6] = [2, 3, 4, 5, 6, 8];
pub const T_PANEL: [u32; 6] = [1, 2, 3, 4, 6, 8];

pub const CLASSES: [(&str, usize); 5] = [
    ("sat_squarefree", 24),
    ("unsat_one_violator", 24),
    ("unsat_generic", 12),
    ("sat_repeated", 12),
    ("sat_perturbed", 12),
];

#[derive(Clone, Debug)]
pub struct Instance {
    pub id: &'static str,
    pub kind: Kind,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub gen: Point,
    pub derived: bool,
}

/// K1 and D1 are frozen in `SEEDS.json`; K3's `b`, `r` and generator are derived here, after the
/// freeze commit, exactly by the rule in `PROTOCOL.md` section 3.
pub fn instances() -> Vec<Instance> {
    let mut out = Vec::new();
    for (id, kind, p, a, b_frozen) in [
        ("K1", Kind::Kummer, 12289u64, 3u64, Some(9u64)),
        ("D1", Kind::Dickson, 8191, 3, Some(2)),
        ("K3", Kind::Kummer, 40961, 3, None),
    ] {
        let f = Fp::new(p);
        let (b, n, gen) = ec::derive_curve(&f, a).expect("the frozen curve rule must succeed");
        if let Some(bf) = b_frozen {
            assert_eq!(b, bf, "{id}: the frozen curve rule must reproduce b={bf}");
        }
        out.push(Instance {
            id,
            kind,
            p,
            a,
            b,
            n,
            gen,
            derived: b_frozen.is_none(),
        });
    }
    out
}

pub fn t_admissible(inst: &Instance, t: u32) -> bool {
    let want = 1u64 << t;
    match inst.kind {
        Kind::Kummer => (inst.p - 1).is_multiple_of(want),
        Kind::Dickson => (inst.p + 1).is_multiple_of(want),
    }
}

/// Composite stream name, keyed by logical stream and cell identity so that scheduling order,
/// worker identity and machine count cannot change any case's random inputs.
fn stream(base: &str, parts: &[String]) -> String {
    let mut s = base.to_string();
    for p in parts {
        s.push(':');
        s.push_str(p);
    }
    s
}

fn rng_for(name: &str, root: &[u8]) -> SplitMix64 {
    SplitMix64::derive(name, root)
}

#[derive(Clone, Debug)]
pub struct Sample {
    pub class: &'static str,
    pub idx: usize,
    pub c: Vec<u64>,
    /// Root multiset where the construction defines one.
    pub roots: Option<Vec<u64>>,
    /// For `sat_perturbed`: the coefficient index and delta applied.
    pub perturbation: Option<(usize, u64)>,
}

fn draw_violator(rng: &mut SplitMix64, p: u64, v: &[u64]) -> u64 {
    loop {
        let x = rng.below(p);
        if !v.contains(&x) {
            return x;
        }
    }
}

/// Build every sample of one class for one cell, in the frozen order.
#[allow(clippy::too_many_arguments)]
pub fn build_samples(
    f: &mut Fp,
    fb: &FactorBase,
    inst: &Instance,
    m: usize,
    t: u32,
    class: &'static str,
    n: usize,
    root: &[u8],
) -> Vec<Sample> {
    let key = [
        inst.id.to_string(),
        format!("m{m}"),
        format!("t{t}"),
        class.to_string(),
    ];
    let mut out = Vec::with_capacity(n);
    match class {
        "sat_squarefree" => {
            let mut rng = rng_for(&stream("poly_sat", &key), root);
            for idx in 0..n {
                let roots = rng.sample_without_replacement(&fb.v, m);
                let c = poly::from_roots(f, &roots);
                out.push(Sample {
                    class,
                    idx,
                    c,
                    roots: Some(roots),
                    perturbation: None,
                });
            }
        }
        "unsat_one_violator" => {
            let mut rng = rng_for(&stream("poly_unsat", &key), root);
            for idx in 0..n {
                let mut roots = rng.sample_without_replacement(&fb.v, m - 1);
                roots.push(draw_violator(&mut rng, inst.p, &fb.v));
                let c = poly::from_roots(f, &roots);
                out.push(Sample {
                    class,
                    idx,
                    c,
                    roots: Some(roots),
                    perturbation: None,
                });
            }
        }
        "unsat_generic" => {
            let mut rng = rng_for(&stream("poly_unsat", &key), root);
            for idx in 0..n {
                let mut c: Vec<u64> = (0..m).map(|_| rng.below(inst.p)).collect();
                c.push(1);
                out.push(Sample {
                    class,
                    idx,
                    c,
                    roots: None,
                    perturbation: None,
                });
            }
        }
        "sat_repeated" => {
            let mut rng = rng_for(&stream("poly_repeat", &key), root);
            for idx in 0..n {
                let picks = rng.sample_without_replacement(&fb.v, m - 1);
                let mut roots = vec![picks[0]];
                roots.extend_from_slice(&picks);
                let c = poly::from_roots(f, &roots);
                out.push(Sample {
                    class,
                    idx,
                    c,
                    roots: Some(roots),
                    perturbation: None,
                });
            }
        }
        "sat_perturbed" => {
            let mut rng = rng_for(&stream("poly_sat", &key), root);
            let mut prng = rng_for(&stream("poly_repeat", &key), root);
            for idx in 0..n {
                let roots = rng.sample_without_replacement(&fb.v, m);
                let mut c = poly::from_roots(f, &roots);
                let ci = prng.below(m as u64) as usize;
                let delta = 1 + prng.below(inst.p - 1);
                c[ci] = f.raw_add(c[ci], delta);
                out.push(Sample {
                    class,
                    idx,
                    c,
                    roots: Some(roots),
                    perturbation: Some((ci, delta)),
                });
            }
        }
        other => panic!("unknown class {other}"),
    }
    out
}

#[derive(Clone, Debug, Default)]
pub struct CellAgg {
    pub n: usize,
    pub accept: [usize; 4],
    pub mul: [Vec<u64>; 4],
    pub ns: [Vec<u128>; 4],
    pub defects: usize,
    pub disagreement_ac: usize,
    pub disagreement_ab: usize,
    pub disagreement_sym: usize,
}

pub const ARMS: [&str; 4] = ["graeffe", "graeffe_sym", "qring", "rootfind"];

/// The per-cell aggregate the report and figure read.
#[derive(Clone, Debug)]
pub struct CellRow {
    pub instance: &'static str,
    pub kind: Kind,
    pub p: u64,
    pub m: usize,
    pub t: u32,
    pub samples: usize,
    /// Median field multiplications per call, indexed by `ARMS`.
    pub median_mul: [u64; 4],
    pub disagreement_ac: usize,
    pub disagreement_ab: usize,
    pub factor_base_setup_mul: u64,
}

fn median_u64(v: &mut [u64]) -> Option<u64> {
    if v.is_empty() {
        return None;
    }
    v.sort_unstable();
    Some(v[v.len() / 2])
}

fn median_u128(v: &mut [u128]) -> Option<u128> {
    if v.is_empty() {
        return None;
    }
    v.sort_unstable();
    Some(v[v.len() / 2])
}

/// The whole measured panel. Writes `data/rows.jsonl` and returns the summary tree.
#[allow(clippy::too_many_lines)]
pub fn run_panel(outdir: &std::path::Path) -> std::io::Result<(J, Vec<CellRow>)> {
    let root = unhex(ROOT_HEX).expect("root hex");
    std::fs::create_dir_all(outdir)?;
    let mut rows = std::io::BufWriter::new(std::fs::File::create(outdir.join("rows.jsonl"))?);

    let insts = instances();
    let mut cell_summaries: Vec<J> = Vec::new();
    let mut cell_rows: Vec<CellRow> = Vec::new();
    let mut instance_meta: Vec<J> = Vec::new();
    let mut total_samples = 0usize;
    let mut total_disagree_ac = 0usize;
    let mut total_disagree_ab_squarefree = 0usize;
    let mut total_defects = 0usize;
    let mut p2_holds = 0usize;
    let mut p2_total = 0usize;
    let mut sym_mismatch = 0usize;
    let mut perturbed_accidental = 0usize;
    // Per input class: samples and accepts per arm (the registered class patterns of section 4).
    let mut by_class: BTreeMap<&'static str, ([usize; 4], usize)> = BTreeMap::new();

    for inst in &insts {
        let mut f = Fp::new(inst.p);
        instance_meta.push(J::obj(vec![
            ("id", J::s(inst.id)),
            ("kind", J::s(inst.kind.as_str())),
            ("p", J::U(inst.p)),
            ("a", J::U(inst.a)),
            ("b", J::U(inst.b)),
            ("r", J::U(inst.n)),
            (
                "generator",
                match inst.gen {
                    Point::Affine { x, y } => J::A(vec![J::U(x), J::U(y)]),
                    Point::Infinity => J::Null,
                },
            ),
            ("derived_after_freeze", J::Bool(inst.derived)),
            ("fixture", J::s("public-synthetic")),
        ]));

        // Factor bases, one per admissible t (target-independent setup).
        let mut bases: BTreeMap<u32, FactorBase> = BTreeMap::new();
        for &t in &T_PANEL {
            if !t_admissible(inst, t) {
                continue;
            }
            if let Some(fb) = tower::build_factor_base(&mut f, inst.kind, t, inst.a, inst.b) {
                bases.insert(t, fb);
            }
        }

        for &t in &T_PANEL {
            let fb = match bases.get(&t) {
                Some(fb) => fb.clone(),
                None => continue,
            };
            for &m in &M_PANEL {
                if (1u64 << t) < m as u64 {
                    continue; // not registered
                }
                let mut agg = CellAgg::default();
                for (class, n) in CLASSES {
                    let samples = build_samples(&mut f, &fb, inst, m, t, class, n, &root);
                    let mut rf_rng = rng_for(
                        &stream(
                            "rootfind",
                            &[
                                inst.id.to_string(),
                                format!("m{m}"),
                                format!("t{t}"),
                                class.to_string(),
                            ],
                        ),
                        &root,
                    );
                    for s in &samples {
                        f.reset();
                        let a = tower::arm_graeffe(&mut f, &s.c, &fb);
                        let asym = tower::arm_graeffe_sym(&mut f, &s.c, &fb);
                        let b = tower::arm_qring(&mut f, &s.c, &fb);
                        let c = tower::arm_rootfind(&mut f, &s.c, &fb, &mut rf_rng);
                        let verdicts = [a, asym, b, c];

                        agg.n += 1;
                        total_samples += 1;
                        let e = by_class.entry(class).or_insert(([0; 4], 0));
                        e.1 += 1;
                        for (i, v) in verdicts.iter().enumerate() {
                            if v.accept {
                                agg.accept[i] += 1;
                                e.0[i] += 1;
                            }
                            agg.mul[i].push(v.mul);
                            agg.ns[i].push(v.ns);
                            if v.defect {
                                agg.defects += 1;
                                total_defects += 1;
                            }
                        }
                        if a.accept != c.accept {
                            agg.disagreement_ac += 1;
                            total_disagree_ac += 1;
                        }
                        if a.accept != asym.accept {
                            agg.disagreement_sym += 1;
                            sym_mismatch += 1;
                        }
                        if a.accept != b.accept {
                            agg.disagreement_ab += 1;
                            if class != "sat_repeated" {
                                total_disagree_ab_squarefree += 1;
                            }
                        }
                        if class == "sat_repeated" {
                            p2_total += 1;
                            if a.accept && c.accept && !b.accept {
                                p2_holds += 1;
                            }
                        }
                        if class == "sat_perturbed" && a.accept {
                            perturbed_accidental += 1;
                        }

                        let row = J::obj(vec![
                            ("instance", J::s(inst.id)),
                            ("kind", J::s(inst.kind.as_str())),
                            ("p", J::U(inst.p)),
                            ("m", J::U(m as u64)),
                            ("t", J::U(t as u64)),
                            ("c_top", J::U(fb.c_top)),
                            ("class", J::s(s.class)),
                            ("sample", J::U(s.idx as u64)),
                            ("poly", J::A(s.c.iter().map(|&v| J::U(v)).collect())),
                            (
                                "roots",
                                match &s.roots {
                                    Some(r) => J::A(r.iter().map(|&v| J::U(v)).collect()),
                                    None => J::Null,
                                },
                            ),
                            (
                                "perturbation",
                                match s.perturbation {
                                    Some((i, d)) => J::A(vec![J::U(i as u64), J::U(d)]),
                                    None => J::Null,
                                },
                            ),
                            (
                                "arms",
                                J::O(
                                    ARMS.iter()
                                        .zip(verdicts.iter())
                                        .map(|(name, v)| {
                                            (
                                                (*name).to_string(),
                                                J::obj(vec![
                                                    ("accept", J::Bool(v.accept)),
                                                    ("mul", J::U(v.mul)),
                                                    ("inv", J::U(v.inv)),
                                                    ("add", J::U(v.add)),
                                                    ("ns", J::U(v.ns as u64)),
                                                    ("defect", J::Bool(v.defect)),
                                                ]),
                                            )
                                        })
                                        .collect(),
                                ),
                            ),
                        ]);
                        writeln!(rows, "{}", row.to_compact())?;
                    }
                }

                let mut med = [0u64; 4];
                for i in 0..4 {
                    let mut v = agg.mul[i].clone();
                    med[i] = median_u64(&mut v).unwrap_or(0);
                }
                cell_rows.push(CellRow {
                    instance: inst.id,
                    kind: inst.kind,
                    p: inst.p,
                    m,
                    t,
                    samples: agg.n,
                    median_mul: med,
                    disagreement_ac: agg.disagreement_ac,
                    disagreement_ab: agg.disagreement_ab,
                    factor_base_setup_mul: fb.setup_mul,
                });

                let arm_json: Vec<(String, J)> = ARMS
                    .iter()
                    .enumerate()
                    .map(|(i, name)| {
                        let mut mul = agg.mul[i].clone();
                        let mut ns = agg.ns[i].clone();
                        (
                            (*name).to_string(),
                            J::obj(vec![
                                ("accepts", J::U(agg.accept[i] as u64)),
                                ("median_mul", J::opt_u(median_u64(&mut mul))),
                                ("min_mul", J::opt_u(mul.first().copied())),
                                ("max_mul", J::opt_u(mul.last().copied())),
                                (
                                    "median_ns_exploratory",
                                    J::opt_u(median_u128(&mut ns).map(|v| v as u64)),
                                ),
                            ]),
                        )
                    })
                    .collect();

                cell_summaries.push(J::obj(vec![
                    ("instance", J::s(inst.id)),
                    ("kind", J::s(inst.kind.as_str())),
                    ("p", J::U(inst.p)),
                    ("m", J::U(m as u64)),
                    ("t", J::U(t as u64)),
                    ("c_top", J::U(fb.c_top)),
                    ("v_size", J::U(fb.v.len() as u64)),
                    ("v_on_curve", J::U(fb.on_curve as u64)),
                    ("factor_base_setup_mul", J::U(fb.setup_mul)),
                    ("samples", J::U(agg.n as u64)),
                    ("defects", J::U(agg.defects as u64)),
                    ("disagreement_graeffe_vs_rootfind", J::U(agg.disagreement_ac as u64)),
                    ("disagreement_graeffe_vs_qring", J::U(agg.disagreement_ab as u64)),
                    ("disagreement_graeffe_vs_sym", J::U(agg.disagreement_sym as u64)),
                    ("arms", J::O(arm_json)),
                ]));
            }
        }
    }
    rows.flush()?;

    Ok((J::obj(vec![
        ("instances", J::A(instance_meta)),
        ("cells", J::A(cell_summaries)),
        (
            "totals",
            J::obj(vec![
                ("samples", J::U(total_samples as u64)),
                ("arm_defects", J::U(total_defects as u64)),
                (
                    "disagreements_graeffe_vs_rootfind",
                    J::U(total_disagree_ac as u64),
                ),
                (
                    "disagreements_graeffe_vs_qring_outside_sat_repeated",
                    J::U(total_disagree_ab_squarefree as u64),
                ),
                ("disagreements_graeffe_vs_sym", J::U(sym_mismatch as u64)),
                ("sat_repeated_samples", J::U(p2_total as u64)),
                ("sat_repeated_p2_pattern_holds", J::U(p2_holds as u64)),
                (
                    "sat_perturbed_accidentally_accepted",
                    J::U(perturbed_accidental as u64),
                ),
                (
                    "by_class",
                    J::O(
                        by_class
                            .iter()
                            .map(|(class, (acc, n))| {
                                (
                                    (*class).to_string(),
                                    J::obj(vec![
                                        ("n", J::U(*n as u64)),
                                        (ARMS[0], J::U(acc[0] as u64)),
                                        (ARMS[1], J::U(acc[1] as u64)),
                                        (ARMS[2], J::U(acc[2] as u64)),
                                        (ARMS[3], J::U(acc[3] as u64)),
                                    ]),
                                )
                            })
                            .collect(),
                    ),
                ),
            ]),
        ),
    ]), cell_rows))
}

/// A/A replay: cell `(K1, m=4, t=4)`, class `sat_squarefree`, replayed from the identical seed.
/// Counters and verdicts must be bitwise identical. Repeatability check, not a sample.
pub fn run_aa_replay() -> J {
    let root = unhex(ROOT_HEX).unwrap();
    let inst = instances().into_iter().find(|i| i.id == "K1").unwrap();
    let mut f = Fp::new(inst.p);
    let fb = tower::build_factor_base(&mut f, inst.kind, 4, inst.a, inst.b).unwrap();

    let once = |f: &mut Fp| -> Vec<(bool, u64, u64, u64)> {
        let samples = build_samples(f, &fb, &inst, 4, 4, "sat_squarefree", 24, &root);
        let mut rf = rng_for(
            &stream(
                "rootfind",
                &[
                    "K1".to_string(),
                    "m4".to_string(),
                    "t4".to_string(),
                    "sat_squarefree".to_string(),
                ],
            ),
            &root,
        );
        let mut out = Vec::new();
        for s in &samples {
            for v in [
                tower::arm_graeffe(f, &s.c, &fb),
                tower::arm_graeffe_sym(f, &s.c, &fb),
                tower::arm_qring(f, &s.c, &fb),
                tower::arm_rootfind(f, &s.c, &fb, &mut rf),
            ] {
                out.push((v.accept, v.mul, v.inv, v.add));
            }
        }
        out
    };
    let a = once(&mut f);
    let b = once(&mut f);
    J::obj(vec![
        ("cell", J::s("K1 m=4 t=4 sat_squarefree")),
        ("replays", J::U(2)),
        ("records_per_replay", J::U(a.len() as u64)),
        ("bitwise_identical", J::Bool(a == b)),
        (
            "note",
            J::s("repeatability check, not an independent sample"),
        ),
    ])
}

/// Ordering null: permuting the root list must leave `C`, every verdict and every counter
/// invariant (the construction is symmetric, so any variation is an implementation defect).
pub fn run_ordering_null() -> J {
    let root = unhex(ROOT_HEX).unwrap();
    let mut checked = 0usize;
    let mut poly_mismatch = 0usize;
    let mut counter_mismatch = 0usize;
    for inst in instances() {
        let mut f = Fp::new(inst.p);
        for t in [3u32, 4] {
            if !t_admissible(&inst, t) {
                continue;
            }
            let fb = match tower::build_factor_base(&mut f, inst.kind, t, inst.a, inst.b) {
                Some(fb) => fb,
                None => continue,
            };
            for m in [2usize, 4] {
                if (1u64 << t) < m as u64 {
                    continue;
                }
                let samples = build_samples(&mut f, &fb, &inst, m, t, "sat_squarefree", 8, &root);
                let mut nrng = rng_for(
                    &stream(
                        "null_permutations",
                        &[inst.id.to_string(), format!("m{m}"), format!("t{t}")],
                    ),
                    &root,
                );
                for s in &samples {
                    let roots = s.roots.clone().unwrap();
                    let perm = nrng.permutation(roots.len());
                    let permuted: Vec<u64> = perm.iter().map(|&i| roots[i]).collect();
                    let c2 = poly::from_roots(&mut f, &permuted);
                    if c2 != s.c {
                        poly_mismatch += 1;
                    }
                    let v1 = tower::arm_graeffe(&mut f, &s.c, &fb);
                    let v2 = tower::arm_graeffe(&mut f, &c2, &fb);
                    if (v1.accept, v1.mul, v1.inv, v1.add) != (v2.accept, v2.mul, v2.inv, v2.add) {
                        counter_mismatch += 1;
                    }
                    checked += 1;
                }
            }
        }
    }
    J::obj(vec![
        ("checked", J::U(checked as u64)),
        ("polynomial_mismatches", J::U(poly_mismatch as u64)),
        ("counter_or_verdict_mismatches", J::U(counter_mismatch as u64)),
    ])
}

/// The matched same-target negation-map Pollard rho reference arm: 32 seeded targets per
/// instance, same binary, same process, same counters. Context anchor only.
pub fn run_rho(outdir: &std::path::Path) -> std::io::Result<J> {
    let root = unhex(ROOT_HEX).unwrap();
    let mut out = std::io::BufWriter::new(std::fs::File::create(outdir.join("rho.jsonl"))?);
    let mut per_instance = Vec::new();
    for inst in instances() {
        let mut f = Fp::new(inst.p);
        let curve = Curve::new(inst.p, inst.a, inst.b);
        let mut rng = rng_for(&stream("rho", &[inst.id.to_string()]), &root);
        let mut muls = Vec::new();
        let mut gops = Vec::new();
        let mut solved = 0usize;
        let mut restarts = 0u64;
        let mut max_steps = 0u64;
        for i in 0..32 {
            let d = 1 + rng.below(inst.n - 1);
            f.reset();
            let r = crate::rho::solve(&mut f, &curve, inst.gen, inst.n, d, &mut rng, 50_000_000);
            if r.verified {
                solved += 1;
                muls.push(r.mul);
                gops.push(r.group_ops);
            }
            restarts += r.restarts;
            max_steps = max_steps.max(r.steps);
            let row = J::obj(vec![
                ("instance", J::s(inst.id)),
                ("target_index", J::U(i)),
                ("target_scalar", J::U(r.target_scalar)),
                ("recovered", J::U(r.recovered)),
                ("verified", J::Bool(r.verified)),
                ("group_ops", J::U(r.group_ops)),
                ("mul", J::U(r.mul)),
                ("inv", J::U(r.inv)),
                ("add", J::U(r.add)),
                ("steps", J::U(r.steps)),
                ("restarts", J::U(r.restarts)),
                ("ns_exploratory", J::U(r.ns as u64)),
            ]);
            writeln!(out, "{}", row.to_compact())?;
        }
        per_instance.push(J::obj(vec![
            ("instance", J::s(inst.id)),
            ("r", J::U(inst.n)),
            ("targets", J::U(32)),
            ("solved_and_verified", J::U(solved as u64)),
            ("median_mul_per_dlp", J::opt_u(median_u64(&mut muls))),
            ("median_group_ops_per_dlp", J::opt_u(median_u64(&mut gops))),
            ("total_restarts", J::U(restarts)),
            ("max_steps", J::U(max_steps)),
            (
                "note",
                J::s("matched same-target negation-map Pollard rho; context anchor, not a speedup comparison: the membership test is one inner step of relation collection"),
            ),
        ]));
    }
    out.flush()?;
    Ok(J::A(per_instance))
}

/// The symbolic degree-growth stage.
pub fn run_symbolic(max_level: u32) -> (J, Vec<symbolic::TowerGrowth>) {
    let p = 12289u64;
    let mut entries = Vec::new();
    let mut growths = Vec::new();
    for m in [2usize, 3, 4, 5] {
        for dickson in [false, true] {
            for which in ["graeffe", "qring"] {
                let g = if which == "graeffe" {
                    symbolic::graeffe_growth(p, m, max_level, dickson)
                } else {
                    symbolic::qring_growth(p, m, max_level, dickson)
                };
                entries.push(J::obj(vec![
                    ("presentation", J::s(g.presentation)),
                    ("m", J::U(g.m as u64)),
                    ("p", J::U(p)),
                    (
                        "levels",
                        J::A(
                            g.levels
                                .iter()
                                .map(|l| {
                                    J::obj(vec![
                                        ("k", J::U(l.k as u64)),
                                        (
                                            "total_degree",
                                            J::opt_u(l.total_degree.map(u64::from)),
                                        ),
                                        ("monomials", J::U(l.monomials as u64)),
                                        ("coeff_muls", J::U(l.coeff_muls)),
                                        ("elapsed_ms", J::U(l.elapsed_ms as u64)),
                                    ])
                                })
                                .collect(),
                        ),
                    ),
                    (
                        "censored",
                        match &g.censored {
                            Some(r) => J::s(r),
                            None => J::Null,
                        },
                    ),
                    ("censored_at_level", J::opt_u(g.censored_at_level.map(u64::from))),
                    ("levels_requested", J::U(max_level as u64)),
                ]));
                growths.push(g);
            }
        }
    }
    (
        J::obj(vec![
            ("p", J::U(p)),
            ("note", J::s("a level is abandoned at the wall or RSS limit, whichever comes first; the abandoned level is not in `levels` and is named by `censored_at_level`")),
            (
                "limits",
                J::obj(vec![
                    ("level_time_limit_ms", J::U(symbolic::LEVEL_TIME_LIMIT_MS as u64)),
                    ("rss_limit_bytes", J::U(symbolic::RSS_LIMIT_BYTES)),
                    ("monomial_budget", J::U(symbolic::MONOMIAL_BUDGET as u64)),
                    (
                        "note",
                        J::s("PROTOCOL.md names a 4 GiB RSS cap; the in-process guard fires at 3 GiB so the process stays strictly under the shared-host 4 GiB rule"),
                    ),
                ]),
            ),
            ("towers", J::A(entries)),
        ]),
        growths,
    )
}

/// Hex SHA-256 of every source file of this crate, for the report's input-hash table.
pub fn source_hashes(src: &std::path::Path) -> std::io::Result<J> {
    let mut files: Vec<_> = std::fs::read_dir(src)?
        .filter_map(|e| e.ok())
        .map(|e| e.path())
        .filter(|p| p.extension().and_then(|s| s.to_str()) == Some("rs"))
        .collect();
    files.sort();
    let mut out = Vec::new();
    for p in files {
        let bytes = std::fs::read(&p)?;
        out.push((
            p.file_name().unwrap().to_string_lossy().to_string(),
            J::s(&hex(&crate::hash::sha256(&bytes))),
        ));
    }
    Ok(J::O(out))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn instances_match_the_frozen_manifest() {
        let insts = instances();
        assert_eq!(insts.len(), 3);
        assert_eq!((insts[0].p, insts[0].b, insts[0].n), (12289, 9, 12143));
        assert_eq!((insts[1].p, insts[1].b, insts[1].n), (8191, 2, 8219));
        assert_eq!(insts[2].p, 40961);
        assert!(insts[2].derived, "K3 must be marked derived after the freeze");
        assert!(crate::field::is_prime(insts[2].n));
    }

    #[test]
    fn registered_cell_count_matches_the_panel_rule() {
        let insts = instances();
        let mut count = 0;
        for inst in &insts {
            for &t in &T_PANEL {
                if !t_admissible(inst, t) {
                    continue;
                }
                for &m in &M_PANEL {
                    if (1u64 << t) >= m as u64 {
                        count += 1;
                    }
                }
            }
        }
        assert_eq!(count, 84, "28 registered cells per instance, 3 instances");
    }

    #[test]
    fn samples_are_reproducible_from_the_frozen_streams() {
        let root = unhex(ROOT_HEX).unwrap();
        let inst = instances().into_iter().find(|i| i.id == "K1").unwrap();
        let mut f = Fp::new(inst.p);
        let fb = tower::build_factor_base(&mut f, inst.kind, 4, inst.a, inst.b).unwrap();
        let a = build_samples(&mut f, &fb, &inst, 4, 4, "sat_squarefree", 6, &root);
        let b = build_samples(&mut f, &fb, &inst, 4, 4, "sat_squarefree", 6, &root);
        assert_eq!(
            a.iter().map(|s| s.c.clone()).collect::<Vec<_>>(),
            b.iter().map(|s| s.c.clone()).collect::<Vec<_>>()
        );
        // every sat_squarefree root lies in V and the roots are distinct
        for s in &a {
            let r = s.roots.clone().unwrap();
            assert_eq!(r.len(), 4);
            let mut sorted = r.clone();
            sorted.sort_unstable();
            sorted.dedup();
            assert_eq!(sorted.len(), 4);
            assert!(r.iter().all(|x| fb.v.contains(x)));
        }
    }

    #[test]
    fn aa_replay_is_bitwise_identical() {
        let j = run_aa_replay().to_compact();
        assert!(j.contains("\"bitwise_identical\":true"), "{j}");
    }

    #[test]
    fn ordering_null_finds_no_variation() {
        let j = run_ordering_null().to_compact();
        assert!(j.contains("\"polynomial_mismatches\":0"), "{j}");
        assert!(j.contains("\"counter_or_verdict_mismatches\":0"), "{j}");
    }
}

/// Replace every timing counter (`"ns":<n>`, `"ns_exploratory":<n>`) by `0` so two JSONL rows
/// compare equal iff every verdict and every counted operation is identical.
fn blunt_ns(line: &str) -> String {
    let b = line.as_bytes();
    let mut out = String::with_capacity(line.len());
    let mut i = 0;
    while i < b.len() {
        let rest = &line[i..];
        if rest.starts_with("\"ns\":") || rest.starts_with("\"ns_exploratory\":") {
            let key_len = if rest.starts_with("\"ns\":") { 5 } else { 17 };
            out.push_str(&rest[..key_len]);
            i += key_len;
            let mut j = i;
            while j < b.len() && b[j].is_ascii_digit() {
                j += 1;
            }
            out.push('0');
            i = j;
        } else {
            let ch = line[i..].chars().next().unwrap();
            out.push(ch);
            i += ch.len_utf8();
        }
    }
    out
}

/// The replay check required by the brief: the panel is re-run from the frozen streams into
/// `outdir/replay/` and every row is compared with the published `outdir/rows.jsonl`, with the
/// wall-time counters blunted. A repeatability check, not an independent sample.
pub fn replay_check(outdir: &std::path::Path) -> std::io::Result<J> {
    let replay_dir = outdir.join("replay");
    let (_summary, cells) = run_panel(&replay_dir)?;
    run_rho(&replay_dir)?;
    let mut diffs = 0usize;
    let mut rows = 0usize;
    let primary = std::fs::read_to_string(outdir.join("rows.jsonl"))?;
    let replay = std::fs::read_to_string(replay_dir.join("rows.jsonl"))?;
    for (a, b) in primary.lines().zip(replay.lines()) {
        rows += 1;
        if blunt_ns(a) != blunt_ns(b) {
            diffs += 1;
        }
    }
    let rho_a = std::fs::read_to_string(outdir.join("rho.jsonl")).ok();
    let rho_b = std::fs::read_to_string(replay_dir.join("rho.jsonl")).ok();
    let rho_diffs = match (&rho_a, &rho_b) {
        (Some(x), Some(y)) => x.lines().zip(y.lines()).filter(|(a, b)| blunt_ns(a) != blunt_ns(b)).count(),
        _ => usize::MAX / 2,
    };
    let same_len = primary.lines().count() == replay.lines().count();
    Ok(J::obj(vec![
        ("note", J::s("replay check: the panel re-run from the frozen streams; verdicts and counted operations must be identical; wall times are blunted; a repeatability check, not an independent sample")),
        ("primary_rows", J::U(primary.lines().count() as u64)),
        ("replay_rows", J::U(replay.lines().count() as u64)),
        ("compared_rows", J::U(rows as u64)),
        ("rows_differing_in_verdict_or_counters", J::U(diffs as u64)),
        ("cells", J::U(cells.len() as u64)),
        ("rho_rows_differing", J::U(rho_diffs as u64)),
        ("identical", J::Bool(diffs == 0 && same_len && rho_a.is_some() && rho_diffs == 0)),
    ]))
}

#[cfg(test)]
mod replay_tests {
    #[test]
    fn blunt_ns_removes_only_timings() {
        let a = super::blunt_ns("{\"arms\":{\"graeffe\":{\"accept\":true,\"mul\":12,\"inv\":0,\"add\":3,\"ns\":12345,\"defect\":false}},\"ns_exploratory\":999}");
        let b = super::blunt_ns("{\"arms\":{\"graeffe\":{\"accept\":true,\"mul\":12,\"inv\":0,\"add\":3,\"ns\":7,\"defect\":false}},\"ns_exploratory\":1}");
        let c = super::blunt_ns("{\"arms\":{\"graeffe\":{\"accept\":false,\"mul\":12,\"inv\":0,\"add\":3,\"ns\":7,\"defect\":false}},\"ns_exploratory\":1}");
        assert_eq!(a, b);
        assert_ne!(a, c);
    }
}
