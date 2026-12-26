//! Exact x-line sampling with sparse Fourier/Radon diagnostics and a fully
//! charged coordinate-only direction extractor for public toy ECDLP instances.

use std::cmp::Ordering;
use std::collections::{HashMap, HashSet};
use std::f64::consts::TAU;
use std::path::PathBuf;

use clap::Args;
use rand::rngs::StdRng;
use rand::seq::SliceRandom;
use rand::{Rng, SeedableRng};
use serde::Serialize;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};

use crate::cryptanalysis::ic_boundary::{
    find_prime_order_curve, invmod, CountedGroup, GroupOps, PrimeInstance, PrimePoint,
};

const STUDY_ID: &str = "radon-xline-20261223-v1";
const LINE_COUNT: u64 = 3;
const LINE_SAMPLES: usize = 12;
const SPARSE_BINS: usize = 4;
const NULL_REPLICATES: usize = 4;

#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct Complex {
    re: f64,
    im: f64,
}

impl Complex {
    fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }

    fn add(self, other: Self) -> Self {
        Self::new(self.re + other.re, self.im + other.im)
    }

    fn sub(self, other: Self) -> Self {
        Self::new(self.re - other.re, self.im - other.im)
    }

    fn mul(self, other: Self) -> Self {
        Self::new(
            self.re * other.re - self.im * other.im,
            self.re * other.im + self.im * other.re,
        )
    }

    fn norm_sqr(self) -> f64 {
        self.re * self.re + self.im * self.im
    }

    fn magnitude(self) -> f64 {
        self.norm_sqr().sqrt()
    }
}

fn root_table(n: usize) -> Vec<Complex> {
    (0..n)
        .map(|k| {
            let angle = -TAU * k as f64 / n as f64;
            Complex::new(angle.cos(), angle.sin())
        })
        .collect()
}

fn dft_with_roots(values: &[f64], roots: &[Complex]) -> Vec<Complex> {
    let n = values.len();
    assert_eq!(roots.len(), n);
    (0..n)
        .map(|k| {
            values
                .iter()
                .enumerate()
                .fold(Complex::default(), |acc, (t, &value)| {
                    acc.add(Complex::new(value, 0.0).mul(roots[(k * t) % n]))
                })
        })
        .collect()
}

fn dft(values: &[f64]) -> Vec<Complex> {
    dft_with_roots(values, &root_table(values.len()))
}

fn parseval_error(values: &[f64], spectrum: &[Complex]) -> f64 {
    let time_energy = values.iter().map(|x| x * x).sum::<f64>();
    let frequency_energy = spectrum.iter().map(|z| z.norm_sqr()).sum::<f64>() / values.len() as f64;
    (time_energy - frequency_energy).abs() / time_energy.max(1.0)
}

#[derive(Clone, Debug, Serialize)]
struct Peak {
    frequency: usize,
    magnitude: f64,
}

#[derive(Clone, Debug, Serialize)]
struct SpectrumSummary {
    top4_energy_ratio: f64,
    wrong_direction_median_ratio: f64,
    first_line_peaks: Vec<Peak>,
    max_parseval_error: f64,
    dft_calls: u64,
    complex_multiplications: u64,
}

fn sparse_peaks(spectrum: &[Complex]) -> Vec<Peak> {
    let mut peaks = spectrum
        .iter()
        .enumerate()
        .skip(1)
        .map(|(frequency, z)| Peak {
            frequency,
            magnitude: z.magnitude(),
        })
        .collect::<Vec<_>>();
    peaks.sort_by(|a, b| {
        b.magnitude
            .partial_cmp(&a.magnitude)
            .unwrap_or(Ordering::Equal)
            .then_with(|| a.frequency.cmp(&b.frequency))
    });
    peaks.truncate(SPARSE_BINS.min(peaks.len()));
    peaks
}

fn top_energy_ratio(spectrum: &[Complex]) -> f64 {
    let total = spectrum.iter().skip(1).map(|z| z.norm_sqr()).sum::<f64>();
    if total == 0.0 {
        return 0.0;
    }
    sparse_peaks(spectrum)
        .iter()
        .map(|peak| peak.magnitude * peak.magnitude)
        .sum::<f64>()
        / total
}

fn line_specs() -> Vec<(u64, u64, u64)> {
    (0..LINE_COUNT)
        .map(|j| (j, 1, 1 + j * LINE_SAMPLES as u64))
        .collect()
}

fn sample_index_lines(phi: &[f64], r: u64, d: u64) -> Vec<Vec<f64>> {
    line_specs()
        .iter()
        .map(|&(u, v, c)| {
            (0..LINE_SAMPLES)
                .map(|t| phi[((c + d * v + (u + d * v) * t as u64) % r) as usize])
                .collect()
        })
        .collect()
}

#[derive(Clone, Debug)]
struct CandidateScore {
    candidate: u64,
    score: f64,
    concentration: f64,
}

#[derive(Clone, Debug)]
struct Extraction {
    candidates: Vec<CandidateScore>,
    observed_spectra: Vec<Vec<Complex>>,
    max_parseval_error: f64,
    dft_calls: u64,
}

fn coordinate_only_spectral_extract(
    phi: &[f64],
    observed_lines: &[Vec<f64>],
) -> Result<Extraction, String> {
    let r = phi.len() as u64;
    if r < 2 || observed_lines.len() != LINE_COUNT as usize {
        return Err("invalid x-line or line count".to_string());
    }
    if observed_lines.iter().any(|line| line.len() != LINE_SAMPLES) {
        return Err("invalid line sample length".to_string());
    }
    let roots = root_table(LINE_SAMPLES);
    let observed_spectra = observed_lines
        .iter()
        .map(|line| dft_with_roots(line, &roots))
        .collect::<Vec<_>>();
    let specs = line_specs();
    let mut candidates = Vec::with_capacity(r as usize);
    for candidate in 0..r {
        let mut residual = 0.0;
        let mut concentration = 0.0;
        for (line_index, &(u, v, c)) in specs.iter().enumerate() {
            let predicted = (0..LINE_SAMPLES)
                .map(|t| phi[((c + candidate * v + (u + candidate * v) * t as u64) % r) as usize])
                .collect::<Vec<_>>();
            let spectrum = dft_with_roots(&predicted, &roots);
            residual += spectrum
                .iter()
                .zip(&observed_spectra[line_index])
                .map(|(&expected, &observed)| expected.sub(observed).norm_sqr())
                .sum::<f64>();
            concentration += top_energy_ratio(&spectrum);
        }
        candidates.push(CandidateScore {
            candidate,
            score: residual / (LINE_COUNT * LINE_SAMPLES as u64) as f64,
            concentration: concentration / LINE_COUNT as f64,
        });
    }
    let max_parseval_error = observed_lines
        .iter()
        .zip(&observed_spectra)
        .map(|(line, spectrum)| parseval_error(line, spectrum))
        .fold(0.0, f64::max);
    Ok(Extraction {
        dft_calls: LINE_COUNT * (r + 1),
        candidates,
        observed_spectra,
        max_parseval_error,
    })
}

fn median(mut values: Vec<f64>) -> f64 {
    assert!(!values.is_empty());
    values.sort_by(|a, b| a.partial_cmp(b).unwrap_or(Ordering::Equal));
    let mid = values.len() / 2;
    if values.len().is_multiple_of(2) {
        (values[mid - 1] + values[mid]) / 2.0
    } else {
        values[mid]
    }
}

fn summarize_extraction(extraction: &Extraction) -> SpectrumSummary {
    let ratio = extraction
        .observed_spectra
        .iter()
        .map(|spectrum| top_energy_ratio(spectrum))
        .sum::<f64>()
        / extraction.observed_spectra.len() as f64;
    SpectrumSummary {
        top4_energy_ratio: ratio,
        wrong_direction_median_ratio: median(
            extraction
                .candidates
                .iter()
                .map(|candidate| candidate.concentration)
                .collect(),
        ),
        first_line_peaks: sparse_peaks(&extraction.observed_spectra[0]),
        max_parseval_error: extraction.max_parseval_error,
        dft_calls: extraction.dft_calls,
        complex_multiplications: extraction.dft_calls * (LINE_SAMPLES * LINE_SAMPLES) as u64,
    }
}

#[derive(Clone, Debug, Serialize)]
struct Replay {
    candidate: u64,
    matches: bool,
    group_ops: GroupOps,
}

#[derive(Clone, Debug, Serialize)]
struct ArmReport {
    arm: String,
    null_replicate: Option<usize>,
    recovered: Option<u64>,
    best_candidate: u64,
    best_score: f64,
    runner_up_candidate: u64,
    runner_up_score: f64,
    best_score_ties: usize,
    true_rank: Option<usize>,
    true_score: Option<f64>,
    best_wrong_score: f64,
    median_wrong_score: f64,
    winner_replay: Replay,
    runner_up_replay: Replay,
    spectrum: SpectrumSummary,
    incremental_group_ops: GroupOps,
    full_group_ops: GroupOps,
    inherited_public_line_additions: u64,
    target_queries: u64,
    unique_target_queries: u64,
    candidate_count: u64,
}

fn replay_candidate(inst: &PrimeInstance, q: PrimePoint, candidate: u64) -> Replay {
    let mut ops = GroupOps::default();
    let point = inst.curve.mul(&mut ops, inst.generator_point(), candidate);
    Replay {
        candidate,
        matches: point == q,
        group_ops: ops,
    }
}

fn ranked_candidates(extraction: &Extraction) -> Vec<&CandidateScore> {
    let mut ranked = extraction.candidates.iter().collect::<Vec<_>>();
    ranked.sort_by(|a, b| {
        a.score
            .partial_cmp(&b.score)
            .unwrap_or(Ordering::Equal)
            .then_with(|| a.candidate.cmp(&b.candidate))
    });
    ranked
}

fn analyze_arm(
    inst: &PrimeInstance,
    q: PrimePoint,
    d: u64,
    phi: &[f64],
    observed_lines: &[Vec<f64>],
    arm: String,
    null_replicate: Option<usize>,
    incremental_group_ops: GroupOps,
    inherited_public_line_additions: u64,
    target_queries: u64,
    unique_target_queries: u64,
) -> Result<ArmReport, String> {
    let extraction = coordinate_only_spectral_extract(phi, observed_lines)?;
    let mut spectrum = summarize_extraction(&extraction);
    spectrum.wrong_direction_median_ratio = median(
        extraction
            .candidates
            .iter()
            .filter(|candidate| candidate.candidate != d)
            .map(|candidate| candidate.concentration)
            .collect(),
    );
    let ranked = ranked_candidates(&extraction);
    let best = ranked[0];
    let runner_up = ranked[1];
    let winner_replay = replay_candidate(inst, q, best.candidate);
    let runner_up_replay = replay_candidate(inst, q, runner_up.candidate);
    let recovered = if winner_replay.matches
        && ranked
            .iter()
            .filter(|candidate| candidate.score == best.score)
            .count()
            == 1
    {
        Some(best.candidate)
    } else {
        None
    };
    let true_candidate = &extraction.candidates[d as usize];
    let true_rank = ranked
        .iter()
        .position(|candidate| candidate.candidate == d)
        .map(|rank| rank + 1);
    let wrong_scores = extraction
        .candidates
        .iter()
        .filter(|candidate| candidate.candidate != d)
        .map(|candidate| candidate.score)
        .collect::<Vec<_>>();
    let mut full_group_ops = incremental_group_ops;
    full_group_ops.adds += inherited_public_line_additions;
    full_group_ops.merge(winner_replay.group_ops);
    full_group_ops.merge(runner_up_replay.group_ops);
    Ok(ArmReport {
        arm,
        null_replicate,
        recovered,
        best_candidate: best.candidate,
        best_score: best.score,
        runner_up_candidate: runner_up.candidate,
        runner_up_score: runner_up.score,
        best_score_ties: ranked
            .iter()
            .filter(|candidate| candidate.score == best.score)
            .count(),
        true_rank,
        true_score: Some(true_candidate.score),
        best_wrong_score: wrong_scores.iter().copied().fold(f64::INFINITY, f64::min),
        median_wrong_score: median(wrong_scores),
        winner_replay,
        runner_up_replay,
        spectrum,
        incremental_group_ops,
        full_group_ops,
        inherited_public_line_additions,
        target_queries,
        unique_target_queries,
        candidate_count: phi.len() as u64,
    })
}

fn public_x_line(inst: &PrimeInstance) -> (Vec<f64>, GroupOps) {
    let r = inst.r;
    let mut ops = GroupOps::default();
    let mut current = PrimePoint::INFINITY;
    let mut phi = Vec::with_capacity(r as usize);
    for _ in 0..r {
        phi.push(if current.infinity {
            inst.curve.p as f64
        } else {
            current.x as f64
        });
        current = inst.curve.add(&mut ops, current, inst.generator_point());
    }
    assert_eq!(current, PrimePoint::INFINITY);
    (phi, ops)
}

fn sample_actual_lines(inst: &PrimeInstance, q: PrimePoint) -> (Vec<Vec<f64>>, GroupOps, u64, u64) {
    let r = inst.r;
    let mut ops = GroupOps::default();
    let mut unique = HashSet::new();
    let mut total = 0;
    let lines = line_specs()
        .iter()
        .map(|&(u, v, c)| {
            let base = inst.curve.mul(&mut ops, inst.generator_point(), c);
            let target = inst.curve.mul(&mut ops, q, v);
            let start = inst.curve.add(&mut ops, base, target);
            let base_step = inst.curve.mul(&mut ops, inst.generator_point(), u);
            let target_step = inst.curve.mul(&mut ops, q, v);
            let step = inst.curve.add(&mut ops, base_step, target_step);
            let mut current = start;
            let mut values = Vec::with_capacity(LINE_SAMPLES);
            for t in 0..LINE_SAMPLES {
                let a = (c + u * t as u64) % r;
                let b = (v + t as u64) % r;
                unique.insert((a, b));
                total += 1;
                values.push(if current.infinity {
                    inst.curve.p as f64
                } else {
                    current.x as f64
                });
                current = inst.curve.add(&mut ops, current, step);
            }
            values
        })
        .collect::<Vec<_>>();
    (lines, ops, total, unique.len() as u64)
}

#[derive(Clone, Debug, Serialize)]
struct ReferenceReport {
    recovered: Option<u64>,
    verified: bool,
    group_ops: GroupOps,
    steps: u64,
    table_entries: Option<u64>,
    restarts: Option<u64>,
}

fn point_key(point: PrimePoint) -> (u64, u64, bool) {
    (point.x, point.y, point.infinity)
}

fn direct_bsgs(inst: &PrimeInstance, q: PrimePoint) -> ReferenceReport {
    let r = inst.r;
    let width = r.isqrt() + 1;
    let mut ops = GroupOps::default();
    let mut babies = HashMap::with_capacity(width as usize);
    let mut current = PrimePoint::INFINITY;
    for j in 0..width {
        babies.entry(point_key(current)).or_insert(j);
        current = inst.curve.add(&mut ops, current, inst.generator_point());
    }
    let stride = inst
        .curve
        .neg(inst.curve.mul(&mut ops, inst.generator_point(), width));
    let mut giant = q;
    let mut steps = 0;
    for i in 0..=width {
        if let Some(&j) = babies.get(&point_key(giant)) {
            let candidate = (i * width + j) % r;
            let replay = inst.curve.mul(&mut ops, inst.generator_point(), candidate);
            if replay == q {
                return ReferenceReport {
                    recovered: Some(candidate),
                    verified: true,
                    group_ops: ops,
                    steps,
                    table_entries: Some(babies.len() as u64),
                    restarts: Some(0),
                };
            }
        }
        giant = inst.curve.add(&mut ops, giant, stride);
        steps += 1;
    }
    ReferenceReport {
        recovered: None,
        verified: false,
        group_ops: ops,
        steps,
        table_entries: Some(babies.len() as u64),
        restarts: Some(0),
    }
}

fn add_mod(a: u64, b: u64, modulus: u64) -> u64 {
    ((a as u128 + b as u128) % modulus as u128) as u64
}

fn sub_mod(a: u64, b: u64, modulus: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        modulus - (b - a)
    }
}

fn rho_step(
    inst: &PrimeInstance,
    q: PrimePoint,
    point: PrimePoint,
    a: u64,
    b: u64,
    ops: &mut GroupOps,
) -> (PrimePoint, u64, u64) {
    let partition = if point.infinity { 0 } else { point.x % 3 };
    match partition {
        0 => (
            inst.curve.add(ops, point, inst.generator_point()),
            add_mod(a, 1, inst.r),
            b,
        ),
        1 => (inst.curve.add(ops, point, q), a, add_mod(b, 1, inst.r)),
        _ => (
            inst.curve.double(ops, point),
            add_mod(a, a, inst.r),
            add_mod(b, b, inst.r),
        ),
    }
}

fn direct_rho(inst: &PrimeInstance, q: PrimePoint) -> ReferenceReport {
    let r = inst.r;
    let cap = 16 * r.isqrt() + 64;
    let mut ops = GroupOps::default();
    let mut total_steps = 0;
    for restart in 0..16u64 {
        let (a0, b0) = (add_mod(1, restart, r), restart % r);
        let base = inst.curve.mul(&mut ops, inst.generator_point(), a0);
        let target = inst.curve.mul(&mut ops, q, b0);
        let start = inst.curve.add(&mut ops, base, target);
        let (mut tortoise, mut ta, mut tb) = (start, a0, b0);
        let (mut hare, mut ha, mut hb) = (start, a0, b0);
        for _ in 0..cap {
            (tortoise, ta, tb) = rho_step(inst, q, tortoise, ta, tb, &mut ops);
            (hare, ha, hb) = rho_step(inst, q, hare, ha, hb, &mut ops);
            (hare, ha, hb) = rho_step(inst, q, hare, ha, hb, &mut ops);
            total_steps += 3;
            if tortoise != hare {
                continue;
            }
            let denominator = sub_mod(tb, hb, r);
            if denominator == 0 {
                break;
            }
            let numerator = sub_mod(ha, ta, r);
            let Some(inverse) = invmod(denominator, r) else {
                break;
            };
            let candidate = ((numerator as u128 * inverse as u128) % r as u128) as u64;
            if inst.curve.mul(&mut ops, inst.generator_point(), candidate) == q {
                return ReferenceReport {
                    recovered: Some(candidate),
                    verified: true,
                    group_ops: ops,
                    steps: total_steps,
                    table_entries: Some(0),
                    restarts: Some(restart),
                };
            }
            break;
        }
    }
    ReferenceReport {
        recovered: None,
        verified: false,
        group_ops: ops,
        steps: total_steps,
        table_entries: Some(0),
        restarts: Some(16),
    }
}

#[derive(Clone, Debug)]
struct CaseSpec {
    id: &'static str,
    kind: &'static str,
    instance: InstanceSpec,
}

#[derive(Clone, Debug)]
enum InstanceSpec {
    Fixed {
        p: u64,
        a: u64,
        b: u64,
        r: u64,
        g: (u64, u64),
    },
    Generated {
        bits: u32,
    },
}

fn case_specs() -> Vec<CaseSpec> {
    vec![
        CaseSpec {
            id: "dev179",
            kind: "development",
            instance: InstanceSpec::Fixed {
                p: 179,
                a: 51,
                b: 41,
                r: 191,
                g: (108, 39),
            },
        },
        CaseSpec {
            id: "dev739",
            kind: "development",
            instance: InstanceSpec::Fixed {
                p: 739,
                a: 242,
                b: 567,
                r: 719,
                g: (559, 630),
            },
        },
        CaseSpec {
            id: "hold10",
            kind: "held_out",
            instance: InstanceSpec::Generated { bits: 10 },
        },
        CaseSpec {
            id: "dev2749",
            kind: "development",
            instance: InstanceSpec::Fixed {
                p: 2749,
                a: 1936,
                b: 200,
                r: 2749,
                g: (1388, 830),
            },
        },
        CaseSpec {
            id: "hold12",
            kind: "held_out",
            instance: InstanceSpec::Generated { bits: 12 },
        },
        CaseSpec {
            id: "hold14",
            kind: "held_out",
            instance: InstanceSpec::Generated { bits: 14 },
        },
        CaseSpec {
            id: "dev10177",
            kind: "larger_fixed_cross_check",
            instance: InstanceSpec::Fixed {
                p: 10177,
                a: 3690,
                b: 7829,
                r: 10321,
                g: (3481, 6440),
            },
        },
        CaseSpec {
            id: "hold16",
            kind: "held_out",
            instance: InstanceSpec::Generated { bits: 16 },
        },
    ]
}

fn derive_seed(case: &str, stream: &str) -> u64 {
    let digest = Sha256::digest(format!("{STUDY_ID}|{case}|{stream}").as_bytes());
    u64::from_le_bytes(digest[..8].try_into().expect("eight digest bytes"))
}

fn materialize_instance(spec: &CaseSpec) -> Result<PrimeInstance, String> {
    match spec.instance {
        InstanceSpec::Fixed { p, a, b, r, g } => Ok(PrimeInstance {
            name: format!("fixed-{}", spec.id),
            curve: crate::cryptanalysis::ic_boundary::PrimeCurve::new(p, a, b)?,
            group_order: r,
            r,
            cofactor: 1,
            generator: g,
        }),
        InstanceSpec::Generated { bits } => {
            find_prime_order_curve(bits, derive_seed(spec.id, "curve"))
        }
    }
}

fn validate_instance(inst: &PrimeInstance) -> Result<(), String> {
    if inst.r < 2 || !inst.curve.is_on_curve(inst.generator_point()) {
        return Err("invalid frozen generator".to_string());
    }
    let mut ops = GroupOps::default();
    if !inst
        .curve
        .mul(&mut ops, inst.generator_point(), inst.r)
        .infinity
    {
        return Err("frozen generator does not have the declared order".to_string());
    }
    Ok(())
}

#[derive(Clone, Debug, Serialize)]
struct CaseReport {
    id: String,
    kind: String,
    name: String,
    p: u64,
    a: u64,
    b: u64,
    r: u64,
    generator: (u64, u64),
    target_q: (u64, u64, bool),
    curve_seed: Option<u64>,
    target_seed: u64,
    null_seeds: Vec<u64>,
    actual: ArmReport,
    random_permutation_nulls: Vec<ArmReport>,
    bsgs: ReferenceReport,
    rho: ReferenceReport,
}

fn negation_matched_permutation(phi: &[f64], rng: &mut StdRng) -> Vec<f64> {
    let r = phi.len();
    assert!(r >= 3 && !r.is_multiple_of(2));
    let pair_count = (r - 1) / 2;
    let mut pair_values = (1..=pair_count).map(|k| phi[k]).collect::<Vec<_>>();
    pair_values.shuffle(rng);
    let mut permuted = vec![phi[0]; r];
    for k in 1..=pair_count {
        permuted[k] = pair_values[k - 1];
        permuted[r - k] = pair_values[k - 1];
    }
    permuted
}

fn run_case(spec: &CaseSpec) -> Result<CaseReport, String> {
    let inst = materialize_instance(spec)?;
    validate_instance(&inst)?;
    let target_seed = derive_seed(spec.id, "target");
    let mut target_rng = StdRng::seed_from_u64(target_seed);
    let d = target_rng.gen_range(1..inst.r);
    let mut fixture_ops = GroupOps::default();
    let q = inst.curve.mul(&mut fixture_ops, inst.generator_point(), d);
    let (phi, public_ops) = public_x_line(&inst);
    let (observed, query_ops, target_queries, unique_target_queries) =
        sample_actual_lines(&inst, q);
    debug_assert_eq!(observed, sample_index_lines(&phi, inst.r, d));
    let mut actual_ops = public_ops;
    actual_ops.merge(query_ops);
    let actual = analyze_arm(
        &inst,
        q,
        d,
        &phi,
        &observed,
        "actual".to_string(),
        None,
        actual_ops,
        0,
        target_queries,
        unique_target_queries,
    )?;
    let mut nulls = Vec::with_capacity(NULL_REPLICATES);
    let mut null_seeds = Vec::with_capacity(NULL_REPLICATES);
    for replicate in 0..NULL_REPLICATES {
        let seed = derive_seed(spec.id, &format!("null-{replicate}"));
        null_seeds.push(seed);
        let mut rng = StdRng::seed_from_u64(seed);
        let (null_phi, arm) = if replicate < 2 {
            let mut permuted = phi.clone();
            permuted.shuffle(&mut rng);
            (permuted, "random_permutation_unconstrained")
        } else {
            (
                negation_matched_permutation(&phi, &mut rng),
                "random_permutation_negation_matched",
            )
        };
        let null_observed = sample_index_lines(&null_phi, inst.r, d);
        nulls.push(analyze_arm(
            &inst,
            q,
            d,
            &null_phi,
            &null_observed,
            arm.to_string(),
            Some(replicate),
            GroupOps::default(),
            public_ops.adds,
            target_queries,
            unique_target_queries,
        )?);
    }
    let bsgs = direct_bsgs(&inst, q);
    let rho = direct_rho(&inst, q);
    Ok(CaseReport {
        id: spec.id.to_string(),
        kind: spec.kind.to_string(),
        name: inst.name,
        p: inst.curve.p,
        a: inst.curve.a,
        b: inst.curve.b,
        r: inst.r,
        generator: inst.generator,
        target_q: (q.x, q.y, q.infinity),
        curve_seed: match spec.instance {
            InstanceSpec::Generated { .. } => Some(derive_seed(spec.id, "curve")),
            InstanceSpec::Fixed { .. } => None,
        },
        target_seed,
        null_seeds,
        actual,
        random_permutation_nulls: nulls,
        bsgs,
        rho,
    })
}

#[derive(Args)]
pub struct RadonCliArgs {
    /// Write the complete deterministic per-case JSON report.
    #[arg(long)]
    output: PathBuf,
}

pub fn run_cli(args: &RadonCliArgs) -> Result<Value, String> {
    let mut seed_identities = HashSet::new();
    let mut seed_values = HashSet::new();
    for spec in case_specs() {
        for stream in ["curve", "target", "null-0", "null-1", "null-2", "null-3"] {
            let identity = format!("{}|{stream}", spec.id);
            if !seed_identities.insert(identity) {
                return Err("duplicate frozen stream identity".to_string());
            }
            if !seed_values.insert(derive_seed(spec.id, stream)) {
                return Err("duplicate derived seed value".to_string());
            }
        }
    }
    let cases = case_specs()
        .iter()
        .map(run_case)
        .collect::<Result<Vec<_>, _>>()?;
    let report = json!({
        "schema": "radon-xline-results/v1",
        "status": "complete",
        "study_id": STUDY_ID,
        "protocol_sha256": "7deaa82902faf34a4555cc79bb4bb094c9f7904a87df373aabae295151a017c2",
        "seed_manifest_sha256": "5952a166470b3e2bb77346771cb2bae4a498b12c21c626e6193625d6ec188895",
        "configuration": {
            "line_count": LINE_COUNT,
            "line_samples": LINE_SAMPLES,
            "sparse_non_dc_bins": SPARSE_BINS,
            "null_replicates": NULL_REPLICATES,
            "prng": "rand 0.8 StdRng ChaCha12; SHA-256 domain-separated u64 child seeds"
        },
        "planted_controls": planted_controls()?,
        "cases": cases,
    });
    let encoded = serde_json::to_string_pretty(&report).map_err(|error| error.to_string())?;
    std::fs::write(&args.output, encoded)
        .map_err(|error| format!("{}: {error}", args.output.display()))?;
    Ok(report)
}

fn finite_radon(values: &[i64], r: usize) -> Result<Vec<Vec<i64>>, String> {
    if values.len() != r * r || r < 2 {
        return Err("Radon input must be a nontrivial square prime grid".to_string());
    }
    let directions = (0..r)
        .map(|v| (1u64, v as u64))
        .chain(std::iter::once((0u64, 1u64)))
        .collect::<Vec<_>>();
    directions
        .into_iter()
        .map(|(u, v)| {
            let inverse = if u == 0 { None } else { invmod(u, r as u64) };
            Ok((0..r)
                .map(|c| {
                    if u == 0 {
                        return (0..r).map(|a| values[a * r + c]).sum();
                    }
                    (0..r)
                        .map(|b| {
                            let offset = (v * b as u64) % r as u64;
                            let a = ((sub_mod(c as u64, offset, r as u64) as u128
                                * inverse.expect("unit normal") as u128)
                                % r as u128) as usize;
                            values[a * r + b]
                        })
                        .sum()
                })
                .collect())
        })
        .collect()
}

fn sparse_dft_2d(values: &[Complex], r: usize) -> Vec<Vec<Complex>> {
    let roots = root_table(r);
    (0..r)
        .map(|ka| {
            (0..r)
                .map(|kb| {
                    let mut sum = Complex::default();
                    for a in 0..r {
                        for b in 0..r {
                            sum = sum.add(values[a * r + b].mul(roots[(ka * a + kb * b) % r]));
                        }
                    }
                    sum
                })
                .collect()
        })
        .collect()
}

fn planted_controls() -> Result<Value, String> {
    let r = 120u64;
    let d = 37;
    let phi = (0..r)
        .map(|k| 100_000.0 + 1_000.0 * (TAU * 7.0 * k as f64 / 12.0).cos())
        .collect::<Vec<_>>();
    let observed = sample_index_lines(&phi, r, d);
    let cosine = coordinate_only_spectral_extract(&phi, &observed)?;
    let cosine_summary = summarize_extraction(&cosine);
    let cosine_candidate = ranked_candidates(&cosine)[0].candidate;
    let cosine_pass = cosine_candidate == d
        && cosine_summary.top4_energy_ratio > 0.95
        && cosine_summary.max_parseval_error < 1e-12;

    let permutation = (0..r)
        .map(|k| ((17 * k + 9) % r) as usize)
        .collect::<Vec<_>>();
    let permuted = permutation
        .iter()
        .map(|&index| phi[index])
        .collect::<Vec<_>>();
    let observed = sample_index_lines(&permuted, r, d);
    let permutation_extraction = coordinate_only_spectral_extract(&permuted, &observed)?;
    let permutation_candidate = ranked_candidates(&permutation_extraction)[0].candidate;

    let grid_order = 5usize;
    let integer_values = (0..grid_order * grid_order)
        .map(|i| (i * i + 3 * i + 1) as i64)
        .collect::<Vec<_>>();
    let projections = finite_radon(&integer_values, grid_order)?;
    let complex_values = integer_values
        .iter()
        .map(|&value| Complex::new(value as f64, 0.0))
        .collect::<Vec<_>>();
    let grid_spectrum = sparse_dft_2d(&complex_values, grid_order);
    let directions = (0..grid_order)
        .map(|v| (1usize, v))
        .chain(std::iter::once((0usize, 1usize)))
        .collect::<Vec<_>>();
    let mut max_slice_error: f64 = 0.0;
    for (direction_index, &(u, v)) in directions.iter().enumerate() {
        let projection = projections[direction_index]
            .iter()
            .map(|&value| value as f64)
            .collect::<Vec<_>>();
        let projection_spectrum = dft(&projection);
        for k in 0..grid_order {
            let error = grid_spectrum[(k * u) % grid_order][(k * v) % grid_order]
                .sub(projection_spectrum[k])
                .magnitude();
            max_slice_error = max_slice_error.max(error);
        }
    }

    let planted = (2usize, 3usize);
    let tone_values = (0..grid_order)
        .flat_map(|a| {
            (0..grid_order)
                .map(|b| {
                    let angle = TAU * (planted.0 * a + planted.1 * b) as f64 / grid_order as f64;
                    Complex::new(angle.cos(), angle.sin())
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let tone_spectrum = sparse_dft_2d(&tone_values, grid_order);
    let mut tone_peaks = tone_spectrum
        .iter()
        .enumerate()
        .flat_map(|(a, row)| {
            row.iter()
                .enumerate()
                .map(move |(b, value)| ((a, b), value.magnitude()))
        })
        .collect::<Vec<_>>();
    tone_peaks.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(Ordering::Equal));
    let tone_pass = tone_peaks[0].0 == planted
        && (tone_peaks[0].1 - (grid_order * grid_order) as f64).abs() < 1e-8
        && tone_peaks[1].1 < 1e-8;
    let all_pass = cosine_pass && permutation_candidate == d && max_slice_error < 1e-8 && tone_pass;
    Ok(json!({
        "all_pass": all_pass,
        "cosine_xline": {
            "pass": cosine_pass,
            "expected_candidate": d,
            "recovered_candidate": cosine_candidate,
            "top4_energy_ratio": cosine_summary.top4_energy_ratio,
            "max_parseval_error": cosine_summary.max_parseval_error,
            "peaks": cosine_summary.first_line_peaks,
        },
        "permuted_xline": {
            "pass": permutation_candidate == d,
            "expected_candidate": d,
            "recovered_candidate": permutation_candidate,
            "permutation": "k -> 17k + 9 mod 120"
        },
        "finite_radon": {
            "pass": max_slice_error < 1e-8,
            "grid_order": grid_order,
            "directions": directions.len(),
            "projection_additions": (grid_order + 1) * grid_order * grid_order,
            "max_fourier_slice_error": max_slice_error
        },
        "single_2d_tone": {
            "pass": tone_pass,
            "expected_frequency": planted,
            "recovered_frequency": tone_peaks[0].0,
            "peak_magnitude": tone_peaks[0].1,
            "second_magnitude": tone_peaks[1].1,
            "dft_complex_multiplications": grid_order.pow(4)
        }
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sparse_dft_recovers_planted_tone_and_parseval() {
        let n = 32;
        let frequency = 5;
        let values = (0..n)
            .map(|t| 100_000.0 + 1_000.0 * (TAU * frequency as f64 * t as f64 / n as f64).cos())
            .collect::<Vec<_>>();
        let spectrum = dft(&values);
        assert!(sparse_peaks(&spectrum)
            .iter()
            .any(|peak| { peak.frequency == frequency || peak.frequency == n - frequency }));
        assert!(parseval_error(&values, &spectrum) < 1e-12);
    }

    #[test]
    fn finite_radon_matches_fourier_slices() {
        let r = 5usize;
        let values = (0..r * r)
            .map(|i| (i * i + 3 * i + 1) as i64)
            .collect::<Vec<_>>();
        let projections = finite_radon(&values, r).expect("Radon projections");
        let complex_values = values
            .iter()
            .map(|&value| Complex::new(value as f64, 0.0))
            .collect::<Vec<_>>();
        let spectrum = sparse_dft_2d(&complex_values, r);
        let directions = (0..r)
            .map(|v| (1usize, v))
            .chain(std::iter::once((0usize, 1usize)))
            .collect::<Vec<_>>();
        for (direction_index, &(u, v)) in directions.iter().enumerate() {
            let projection = projections[direction_index]
                .iter()
                .map(|&value| value as f64)
                .collect::<Vec<_>>();
            let projection_spectrum = dft(&projection);
            for k in 0..r {
                let slice = spectrum[(k * u) % r][(k * v) % r];
                let error = slice.sub(projection_spectrum[k]).magnitude();
                assert!(error < 1e-8, "slice error {error}");
            }
        }
    }

    #[test]
    fn planted_2d_tone_has_exact_sparse_direction() {
        let r = 5usize;
        let planted = (2usize, 3usize);
        let values = (0..r)
            .flat_map(|a| {
                (0..r)
                    .map(|b| {
                        let angle = TAU * (planted.0 * a + planted.1 * b) as f64 / r as f64;
                        Complex::new(angle.cos(), angle.sin())
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let spectrum = sparse_dft_2d(&values, r);
        let mut peaks = spectrum
            .iter()
            .enumerate()
            .flat_map(|(a, row)| {
                row.iter()
                    .enumerate()
                    .map(move |(b, value)| ((a, b), value.magnitude()))
            })
            .collect::<Vec<_>>();
        peaks.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(Ordering::Equal));
        assert_eq!(peaks[0].0, planted);
        assert!((peaks[0].1 - (r * r) as f64).abs() < 1e-9);
        assert!(peaks[1].1 < 1e-9);
    }

    #[test]
    fn actual_line_sampling_matches_the_public_xline() {
        let spec = &case_specs()[0];
        let inst = materialize_instance(spec).expect("fixed curve");
        let d = 62;
        let mut fixture_ops = GroupOps::default();
        let q = inst.curve.mul(&mut fixture_ops, inst.generator_point(), d);
        let (phi, _) = public_x_line(&inst);
        let (observed, _, queries, unique_queries) = sample_actual_lines(&inst, q);
        assert_eq!(observed, sample_index_lines(&phi, inst.r, d));
        assert_eq!(queries, 36);
        assert_eq!(unique_queries, 36);
    }

    #[test]
    fn coordinate_extractor_recovers_curve_and_matched_random_permutation() {
        let spec = &case_specs()[0];
        let inst = materialize_instance(spec).expect("fixed curve");
        let d = 73;
        let (phi, _) = public_x_line(&inst);
        let observed = sample_index_lines(&phi, inst.r, d);
        let extraction = coordinate_only_spectral_extract(&phi, &observed).expect("extraction");
        assert_eq!(ranked_candidates(&extraction)[0].candidate, d);
        let mut null_phi = phi;
        null_phi.shuffle(&mut StdRng::seed_from_u64(derive_seed(spec.id, "null-0")));
        let null_observed = sample_index_lines(&null_phi, inst.r, d);
        let null_extraction =
            coordinate_only_spectral_extract(&null_phi, &null_observed).expect("null extraction");
        assert_eq!(ranked_candidates(&null_extraction)[0].candidate, d);
    }

    #[test]
    fn planted_cosine_and_permutation_controls_recover_exact_direction() {
        let r = 120u64;
        let d = 37;
        let phi = (0..r)
            .map(|k| 100_000.0 + 1_000.0 * (TAU * 7.0 * k as f64 / 12.0).cos())
            .collect::<Vec<_>>();
        let observed = sample_index_lines(&phi, r, d);
        let extraction = coordinate_only_spectral_extract(&phi, &observed).expect("cosine control");
        assert_eq!(ranked_candidates(&extraction)[0].candidate, d);
        let ratio = summarize_extraction(&extraction).top4_energy_ratio;
        assert!(ratio > 0.95, "planted top-4 energy ratio was {ratio}");

        let permutation = (0..r)
            .map(|k| ((17 * k + 9) % r) as usize)
            .collect::<Vec<_>>();
        let permuted = permutation
            .iter()
            .map(|&index| phi[index])
            .collect::<Vec<_>>();
        let observed = sample_index_lines(&permuted, r, d);
        let extraction =
            coordinate_only_spectral_extract(&permuted, &observed).expect("permutation");
        assert_eq!(ranked_candidates(&extraction)[0].candidate, d);
    }

    #[test]
    fn direct_references_replay_same_target_at_growing_orders() {
        for spec in case_specs().iter().take(3) {
            let inst = materialize_instance(spec).expect("instance");
            let d = 1 + derive_seed(spec.id, "target") % (inst.r - 1);
            let mut ops = GroupOps::default();
            let q = inst.curve.mul(&mut ops, inst.generator_point(), d);
            let bsgs = direct_bsgs(&inst, q);
            assert_eq!(bsgs.recovered, Some(d));
            assert!(bsgs.verified);
            let rho = direct_rho(&inst, q);
            assert_eq!(rho.recovered, Some(d));
            assert!(rho.verified);
        }
    }

    #[test]
    fn negation_matched_null_preserves_symmetry_and_multiset() {
        let spec = &case_specs()[0];
        let inst = materialize_instance(spec).expect("fixed curve");
        let (phi, _) = public_x_line(&inst);
        let mut rng = StdRng::seed_from_u64(derive_seed(spec.id, "null-2"));
        let permuted = negation_matched_permutation(&phi, &mut rng);
        assert_eq!(permuted[0], phi[0]);
        for k in 1..phi.len() {
            assert_eq!(permuted[k], permuted[phi.len() - k]);
        }
        let mut expected = phi;
        let mut observed = permuted;
        expected.sort_by(f64::total_cmp);
        observed.sort_by(f64::total_cmp);
        assert_eq!(expected, observed);
    }

    #[test]
    fn frozen_child_seeds_are_stable_and_distinct() {
        let seeds = ["curve", "target", "null-0", "null-1", "null-2", "null-3"]
            .iter()
            .map(|stream| derive_seed("hold12", stream))
            .collect::<HashSet<_>>();
        assert_eq!(seeds.len(), 6);
        assert_eq!(
            derive_seed("hold12", "target"),
            derive_seed("hold12", "target")
        );
    }
}
