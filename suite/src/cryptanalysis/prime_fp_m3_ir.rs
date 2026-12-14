//! Typed canonical IR and seeded instance generator for the prime-field
//! arity-three CDCL(T) screen (continuation lead 1 of
//! `problems/prime-field-m3-cdclt-implementation.md`).
//!
//! The typed IR is the source-bound representation of the `prime-field-m3-ir/v1`
//! canonical format (byte layout per the landed oracle's `canonical_ir`):
//! parse, full type-check against the protocol's fixed semantic predicate,
//! and byte-identical emit. The generator produces disclosed development
//! instances in the protocol's three semantic classes — planted (known
//! witness), natural (seeded target + windows, no planted solution) and
//! exact-UNSAT (seeded search verified to have an empty model set by the
//! independent exhaustive enumeration) — with a recorded seed manifest.
//!
//! Development scope: the protocol is a hardened DRAFT; there is no frozen
//! protocol hash yet, so the census uses an explicit dev seed (FNV-1a of a
//! recorded derivation string). At freeze the seed derivation becomes
//! "seeds derived from the frozen protocol hash" (PROTOCOL.md, "Ladder,
//! representation admission, and controls"). No held-out data here.
//!
//! Sources checked:
//! - cryptanalysis:experiments/prime-field-m3-cdclt-20261031/PROTOCOL.md
//!   (fixed semantic predicate; classes; seed rule),
//!   cryptanalysis:experiments/prime-field-m3-cdclt-20261031/development_oracle.cpp
//!   (canonical IR layout),
//!   cryptanalysis:suite/src/cryptanalysis/prime_fp_trail_truth.rs (independent
//!   ground truth reused for validation),
//! - problems/prime-field-m3-cdclt-implementation.md (continuation lead 1).

use std::collections::BTreeMap;
use std::path::PathBuf;

use clap::{Args, Subcommand};
use serde_json::{json, Value};

use crate::cryptanalysis::prime_fp_trail_truth::{
    exhaustive_models_for, first_valid_curve, fixture_with_triple, is_prime, nonsingular,
    representatives, two_window_models_for, Curve, Fp, Fixture, Point,
};

pub type Result<T> = std::result::Result<T, String>;

// ---------------------------------------------------------------------------
// Typed canonical IR
// ---------------------------------------------------------------------------

pub const IR_MAGIC: &str = "prime-field-m3-ir/v1";
pub const SELECTOR_SEMANTICS: &str = "abscissa-plus-rational-lift-sign";
pub const FIELD_RANGE: &str = "unsigned-less-than-p";
pub const EXACTLY_ONE: &str = "sinz-sequential-plus-at-least-one";

/// Typed canonical IR of one prime-field m3 instance. Encoding identities are
/// fixed (the protocol selects the Sinz sequential exactly-one and the
/// unsigned range predicate; the summand is (window, x, rational-lift sign)).
#[derive(Clone, Debug)]
pub struct TypedIr {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub group_order: u64,
    pub target: (u64, u64),
    pub windows: [Vec<u64>; 3],
}

impl TypedIr {
    /// Parse the canonical IR text. Strict: magic line, every required key
    /// exactly once, exact encoding identities, no unknown keys.
    pub fn parse(text: &str) -> Result<TypedIr> {
        let mut lines = text.lines();
        let magic = lines.next().unwrap_or("");
        if magic != IR_MAGIC {
            return Err(format!("bad IR magic: {magic:?}"));
        }
        let mut fields: BTreeMap<String, String> = BTreeMap::new();
        for line in lines {
            if line.is_empty() {
                continue;
            }
            let eq = line.find('=').ok_or_else(|| format!("bad IR line: {line:?}"))?;
            let key = &line[..eq];
            let value = &line[eq + 1..];
            let known = matches!(
                key,
                "p" | "a" | "b" | "group_order" | "target" | "selector_semantics"
                    | "field_range" | "exactly_one" | "window0" | "window1" | "window2"
            );
            if !known {
                return Err(format!("unknown IR key: {key:?}"));
            }
            if fields.insert(key.to_string(), value.to_string()).is_some() {
                return Err(format!("duplicate IR key: {key:?}"));
            }
        }
        let required = [
            "p", "a", "b", "group_order", "target", "selector_semantics", "field_range",
            "exactly_one", "window0", "window1", "window2",
        ];
        for key in required {
            if !fields.contains_key(key) {
                return Err(format!("missing IR key: {key:?}"));
            }
        }
        if fields["selector_semantics"] != SELECTOR_SEMANTICS {
            return Err("bad selector_semantics identity".to_string());
        }
        if fields["field_range"] != FIELD_RANGE {
            return Err("bad field_range identity".to_string());
        }
        if fields["exactly_one"] != EXACTLY_ONE {
            return Err("bad exactly_one identity".to_string());
        }
        let num = |key: &str| -> Result<u64> {
            fields[key]
                .parse::<u64>()
                .map_err(|_| format!("non-integer IR value for {key:?}"))
        };
        let mut target = fields["target"].split(',');
        let (tx, ty) = (
            target.next().and_then(|v| v.parse().ok()).ok_or("bad target")?,
            target.next().and_then(|v| v.parse().ok()).ok_or("bad target")?,
        );
        if target.next().is_some() {
            return Err("target has extra components".to_string());
        }
        let mut windows: [Vec<u64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
        windows[0] = parse_window(&fields["window0"])?;
        windows[1] = parse_window(&fields["window1"])?;
        windows[2] = parse_window(&fields["window2"])?;
        Ok(TypedIr {
            p: num("p")?,
            a: num("a")?,
            b: num("b")?,
            group_order: num("group_order")?,
            target: (tx, ty),
            windows,
        })
    }

    /// Full type-check against the protocol's fixed semantic predicate:
    /// odd prime field, nonsingular curve, odd prime whole-group order
    /// recomputed from the curve, finite non-2-torsion rational target on the
    /// curve, non-empty pairwise-disjoint windows with in-range words.
    pub fn validate(&self) -> Result<()> {
        if self.p <= 3 || self.p >= (1u64 << 32) || !is_prime(self.p) {
            return Err("field prime out of development range".to_string());
        }
        let fp = Fp::new(self.p);
        if !nonsingular(fp, self.a, self.b) {
            return Err("singular curve".to_string());
        }
        if !is_prime(self.group_order) || self.group_order % 2 == 0 {
            return Err("whole group order is not odd prime".to_string());
        }
        let curve = Curve::new(self.p, self.a, self.b);
        if curve.rational_group_order() != self.group_order {
            return Err("wrong whole-group order".to_string());
        }
        let (tx, ty) = self.target;
        if tx >= self.p || ty >= self.p || ty == 0 {
            return Err("target must be a finite non-2-torsion rational point".to_string());
        }
        let target = Point {
            infinity: false,
            x: crate::cryptanalysis::prime_fp_trail_truth::Fp2 { a: tx, b: 0 },
            y: crate::cryptanalysis::prime_fp_trail_truth::Fp2 { a: ty, b: 0 },
        };
        if !curve.on_curve(&target) {
            return Err("target off curve".to_string());
        }
        for window in &self.windows {
            if window.is_empty() {
                return Err("empty factor-base window".to_string());
            }
            for &x in window {
                if x >= self.p {
                    return Err("window word outside field domain".to_string());
                }
            }
        }
        let mut seen = std::collections::HashSet::new();
        for window in &self.windows {
            for &x in window {
                if !seen.insert(x) {
                    return Err("factor-base windows overlap in abscissa".to_string());
                }
            }
        }
        Ok(())
    }

    /// Byte-identical canonical emit (same layout as the oracle's
    /// canonical_ir; round-trip tested).
    pub fn emit(&self) -> String {
        let mut out = String::new();
        out.push_str(IR_MAGIC);
        out.push('\n');
        out.push_str(&format!("p={}\n", self.p));
        out.push_str(&format!("a={}\n", self.a));
        out.push_str(&format!("b={}\n", self.b));
        out.push_str(&format!("group_order={}\n", self.group_order));
        out.push_str(&format!("target={},{}\n", self.target.0, self.target.1));
        out.push_str("selector_semantics=abscissa-plus-rational-lift-sign\n");
        out.push_str("field_range=unsigned-less-than-p\n");
        out.push_str("exactly_one=sinz-sequential-plus-at-least-one\n");
        for (i, window) in self.windows.iter().enumerate() {
            out.push_str(&format!(
                "window{}={}\n",
                i,
                window
                    .iter()
                    .map(ToString::to_string)
                    .collect::<Vec<_>>()
                    .join(",")
            ));
        }
        out
    }

    /// The underlying fixture form (planted witness is not part of the IR;
    /// `planted` is supplied by the generator for the planted class).
    pub fn to_fixture(&self, planted: [Point; 3]) -> Result<Fixture> {
        let curve = Curve::new(self.p, self.a, self.b);
        let fixture = Fixture {
            curve,
            group_order: self.group_order,
            windows: self.windows.clone(),
            planted,
            target: Point {
                infinity: false,
                x: crate::cryptanalysis::prime_fp_trail_truth::Fp2 {
                    a: self.target.0,
                    b: 0,
                },
                y: crate::cryptanalysis::prime_fp_trail_truth::Fp2 {
                    a: self.target.1,
                    b: 0,
                },
            },
        };
        crate::cryptanalysis::prime_fp_trail_truth::validate_instance(&fixture)?;
        Ok(fixture)
    }
}

fn parse_window(value: &str) -> Result<Vec<u64>> {
    let mut out = Vec::new();
    for item in value.split(',') {
        if item.is_empty() {
            continue;
        }
        out.push(item.parse::<u64>().map_err(|_| format!("non-integer window word: {item:?}"))?);
    }
    Ok(out)
}

// ---------------------------------------------------------------------------
// Seeded generator (development census)
// ---------------------------------------------------------------------------

/// Deterministic SplitMix64 — no external RNG dependency; the seed manifest
/// records the exact stream. (At freeze the protocol-hash derivation replaces
/// the dev seed; the PRNG itself stays pinned.)
#[derive(Clone, Copy)]
pub struct Splitmix64(u64);

impl Splitmix64 {
    pub fn new(seed: u64) -> Self {
        Self(seed)
    }

    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }

    pub fn below(&mut self, n: u64) -> u64 {
        if n == 0 {
            0
        } else {
            self.next_u64() % n
        }
    }
}

/// Fisher–Yates shuffle with the pinned PRNG.
fn shuffle<T>(items: &mut [T], rng: &mut Splitmix64) {
    for i in (1..items.len()).rev() {
        let j = rng.below(i as u64 + 1) as usize;
        items.swap(i, j);
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum InstanceClass {
    Planted,
    Natural,
    ExactUnsat,
}

impl InstanceClass {
    pub fn parse(s: &str) -> Result<Self> {
        match s {
            "planted" => Ok(Self::Planted),
            "natural" => Ok(Self::Natural),
            "exact-unsat" => Ok(Self::ExactUnsat),
            _ => Err(format!("unknown instance class: {s:?} (planted|natural|exact-unsat)")),
        }
    }

    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Planted => "planted",
            Self::Natural => "natural",
            Self::ExactUnsat => "exact-unsat",
        }
    }
}

#[derive(Clone, Debug)]
pub struct GeneratedInstance {
    pub class: InstanceClass,
    pub index: usize,
    pub child_seed: u64,
    pub ir: TypedIr,
    /// Planted witness (x, y) per summand — planted class only.
    pub witness: Option<Vec<(u64, u64)>>,
}

/// All rational points with y != 0 (the protocol's non-2-torsion target pool).
fn target_pool(p: u64, a: u64, b: u64) -> Vec<(u64, u64)> {
    let curve = Curve::new(p, a, b);
    let mut pool = Vec::new();
    for x in 0..p {
        for y in curve.rational_points_at_x(x) {
            if y != 0 {
                pool.push((x, y));
            }
        }
    }
    pool
}

fn window_split(total: u64) -> [usize; 3] {
    // sizes summing to `total`, window 0 the largest (matches the fixture's
    // 3,2,2-style split at p=7)
    [
        ((total + 2) / 3) as usize,
        ((total + 1) / 3) as usize,
        (total / 3) as usize,
    ]
}

fn generate_one(class: InstanceClass, prime: u64, child_seed: u64) -> Result<GeneratedInstance> {
    let (a, b, order) =
        first_valid_curve(prime).ok_or_else(|| format!("no valid curve for p={prime}"))?;
    let mut rng = Splitmix64::new(child_seed);

    match class {
        InstanceClass::Planted => {
            let (reps, _) = representatives(prime, a, b);
            if reps.len() < 3 {
                return Err("too few rational abscissae for a planted triple".to_string());
            }
            let n = reps.len() as u64;
            let mut idx = [0u64; 3];
            let mut tries = 0;
            loop {
                idx[0] = rng.below(n);
                idx[1] = rng.below(n);
                idx[2] = rng.below(n);
                idx.sort();
                if idx[0] != idx[1] && idx[1] != idx[2] {
                    break;
                }
                tries += 1;
                if tries > 10_000 {
                    return Err("planted triple sampling did not converge".to_string());
                }
            }
            let fixture = fixture_with_triple(prime, (idx[0] as usize, idx[1] as usize, idx[2] as usize))?;
            let ir = TypedIr {
                p: prime,
                a: fixture.curve.a,
                b: fixture.curve.b,
                group_order: fixture.group_order,
                target: (fixture.target.x.a, fixture.target.y.a),
                windows: fixture.windows.clone(),
            };
            let witness = fixture
                .planted
                .iter()
                .map(|pt| (pt.x.a, pt.y.a))
                .collect::<Vec<_>>();
            Ok(GeneratedInstance {
                class,
                index: 0,
                child_seed,
                ir,
                witness: Some(witness),
            })
        }
        InstanceClass::Natural => {
            let pool = target_pool(prime, a, b);
            if pool.is_empty() {
                return Err("no non-2-torsion rational target available".to_string());
            }
            let (tx, ty) = pool[rng.below(pool.len() as u64) as usize];
            let mut abscissae: Vec<u64> = (0..prime).collect();
            shuffle(&mut abscissae, &mut rng);
            let sizes = window_split(prime);
            if sizes.iter().sum::<usize>() != prime as usize {
                return Err("window split does not cover the field".to_string());
            }
            let mut windows: [Vec<u64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
            let mut cursor = 0usize;
            for w in 0..3 {
                windows[w].extend_from_slice(&abscissae[cursor..cursor + sizes[w]]);
                cursor += sizes[w];
                windows[w].sort_unstable();
            }
            let ir = TypedIr {
                p: prime,
                a,
                b,
                group_order: order,
                target: (tx, ty),
                windows,
            };
            ir.validate()?;
            Ok(GeneratedInstance {
                class,
                index: 0,
                child_seed,
                ir,
                witness: None,
            })
        }
        InstanceClass::ExactUnsat => {
            let pool = target_pool(prime, a, b);
            if pool.is_empty() {
                return Err("no non-2-torsion rational target available".to_string());
            }
            let curve = Curve::new(prime, a, b);
            let window_size = (prime / 12).max(2) as usize;
            for _attempt in 0..10_000u32 {
                let (tx, ty) = pool[rng.below(pool.len() as u64) as usize];
                let mut abscissae: Vec<u64> = (0..prime).collect();
                shuffle(&mut abscissae, &mut rng);
                let mut windows: [Vec<u64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
                let mut cursor = 0usize;
                let mut ok = true;
                for w in 0..3 {
                    if cursor + window_size > abscissae.len() {
                        ok = false;
                        break;
                    }
                    windows[w].extend_from_slice(&abscissae[cursor..cursor + window_size]);
                    cursor += window_size;
                    windows[w].sort_unstable();
                }
                if !ok {
                    continue;
                }
                let ir = TypedIr {
                    p: prime,
                    a,
                    b,
                    group_order: order,
                    target: (tx, ty),
                    windows: windows.clone(),
                };
                ir.validate()?;
                let target = Point {
                    infinity: false,
                    x: crate::cryptanalysis::prime_fp_trail_truth::Fp2 { a: tx, b: 0 },
                    y: crate::cryptanalysis::prime_fp_trail_truth::Fp2 { a: ty, b: 0 },
                };
                let truth = exhaustive_models_for(&curve, &windows, &target)?;
                if truth.model_keys.is_empty() && truth.two_window_parity {
                    return Ok(GeneratedInstance {
                        class,
                        index: 0,
                        child_seed,
                        ir,
                        witness: None,
                    });
                }
            }
            Err("no exact-UNSAT instance found within the search cap".to_string())
        }
    }
}

/// Dev-census seed manifest: the protocol is not frozen, so the base seed is
/// the 64-bit FNV-1a of a recorded derivation string; at freeze the protocol
/// hash replaces it. Child streams: `child_seed = base_seed + class_index*1000
/// + instance_index` (recorded per instance).
pub const DEV_SEED_DERIVATION: &str = "prime-field-m3-cdclt-dev-census-20261213";

pub fn dev_base_seed() -> u64 {
    // FNV-1a 64 of the derivation string (no external dependency)
    let mut hash: u64 = 0xcbf29ce484222325;
    for byte in DEV_SEED_DERIVATION.as_bytes() {
        hash ^= u64::from(*byte);
        hash = hash.wrapping_mul(0x100000001b3);
    }
    hash
}

pub fn child_seed(base_seed: u64, class_index: usize, instance_index: usize) -> u64 {
    base_seed.wrapping_add(class_index as u64 * 1000 + instance_index as u64)
}

/// Generate `count` instances of one class. Returns (instances, manifest).
pub fn generate_class(
    class: InstanceClass,
    prime: u64,
    count: usize,
    base_seed: Option<u64>,
) -> Result<(Vec<GeneratedInstance>, Value)> {
    let base = base_seed.unwrap_or_else(dev_base_seed);
    let class_index = match class {
        InstanceClass::Planted => 0,
        InstanceClass::Natural => 1,
        InstanceClass::ExactUnsat => 2,
    };
    let mut instances = Vec::new();
    let mut seed_manifest = Vec::new();
    for i in 0..count {
        let seed = child_seed(base, class_index, i);
        let mut instance = generate_one(class, prime, seed)?;
        instance.index = i;
        seed_manifest.push(json!({"index": i, "child_seed": seed}));
        instances.push(instance);
    }
    let manifest = json!({
        "kind": "fp_m3_census_seed_manifest/v1",
        "class": class.as_str(),
        "prime": prime,
        "count": count,
        "prng": "splitmix64",
        "base_seed": base,
        "base_seed_source": if base_seed.is_some() { "explicit" } else { "dev-fnv1a" },
        "dev_seed_derivation": DEV_SEED_DERIVATION,
        "child_seed_rule": "child_seed = base_seed + class_index*1000 + instance_index (mod 2^64); class_index: planted=0, natural=1, exact-unsat=2",
        "seed_manifest": seed_manifest,
        "protocol_hash": null,
        "note": "protocol is a draft: no frozen protocol hash yet; at freeze, seeds derive from the protocol hash (PROTOCOL.md)",
    });
    Ok((instances, manifest))
}

// ---------------------------------------------------------------------------
// CLI
// ---------------------------------------------------------------------------

#[derive(Args, Clone, Debug)]
pub struct FpM3IrArgs {
    #[command(subcommand)]
    pub action: FpM3IrAction,
}

#[derive(Subcommand, Clone, Debug)]
pub enum FpM3IrAction {
    /// Parse, type-check and byte-compare re-emit of a canonical IR file.
    Ir(IrCheckArgs),
    /// Generate a disclosed development census for one class and write IR +
    /// ground-truth receipts + seed manifest.
    Census(CensusArgs),
}

#[derive(Args, Clone, Debug)]
pub struct IrCheckArgs {
    #[arg(long)]
    pub ir: PathBuf,
}

#[derive(Args, Clone, Debug)]
pub struct CensusArgs {
    #[arg(long)]
    pub prime: u64,
    #[arg(long)]
    pub class: String,
    #[arg(long, default_value_t = 2)]
    pub count: usize,
    #[arg(long)]
    pub seed: Option<u64>,
    #[arg(long)]
    pub out: PathBuf,
}

pub fn run_cli(args: &FpM3IrArgs) -> Result<Value> {
    match &args.action {
        FpM3IrAction::Ir(a) => {
            let text = std::fs::read_to_string(&a.ir)
                .map_err(|e| format!("IR file unreadable: {e}"))?;
            let ir = TypedIr::parse(&text)?;
            ir.validate()?;
            let reemitted = ir.emit();
            if reemitted != text {
                return Err("IR re-emit is not byte-identical".to_string());
            }
            Ok(json!({
                "schema_version": 1,
                "operation": "fp-m3-ir-check",
                "status": "checks_passed",
                "kind": "fp_m3_ir_check_receipt/v1",
                "ir": a.ir.display().to_string(),
                "pass": true,
            }))
        }
        FpM3IrAction::Census(a) => {
            let class = InstanceClass::parse(&a.class)?;
            let (instances, manifest) = generate_class(class, a.prime, a.count, a.seed)?;
            std::fs::create_dir_all(&a.out)
                .map_err(|e| format!("output dir not writable: {e}"))?;
            std::fs::write(a.out.join("census_manifest.json"), serde_json::to_string_pretty(&manifest).unwrap() + "\n")
                .map_err(|e| e.to_string())?;
            let mut instance_receipts = Vec::new();
            for instance in &instances {
                let ir_text = instance.ir.emit();
                instance.ir.validate()?;
                let ir_path = a.out.join(format!("instance_{}.txt", instance.index));
                std::fs::write(&ir_path, ir_text.as_bytes()).map_err(|e| e.to_string())?;
                // independent ground truth for the instance
                let curve = Curve::new(instance.ir.p, instance.ir.a, instance.ir.b);
                let target = Point {
                    infinity: false,
                    x: crate::cryptanalysis::prime_fp_trail_truth::Fp2 {
                        a: instance.ir.target.0,
                        b: 0,
                    },
                    y: crate::cryptanalysis::prime_fp_trail_truth::Fp2 {
                        a: instance.ir.target.1,
                        b: 0,
                    },
                };
                let truth = exhaustive_models_for(&curve, &instance.ir.windows, &target)?;
                let two_window = two_window_models_for(&curve, &instance.ir.windows, &target)?;
                let mut sorted = truth.model_keys.clone();
                sorted.sort();
                let mut two_sorted = two_window;
                two_sorted.sort();
                if sorted != two_sorted {
                    return Err(format!(
                        "instance {}: exhaustive/two-window model-set mismatch",
                        instance.index
                    ));
                }
                let truth_receipt = json!({
                    "kind": "fp_m3_instance_truth/v1",
                    "class": instance.class.as_str(),
                    "index": instance.index,
                    "child_seed": instance.child_seed,
                    "fp2_candidates": truth.candidates,
                    "projected_models": truth.model_keys.len(),
                    "model_keys": truth.model_keys,
                    "two_window_parity": truth.two_window_parity,
                    "planted_witness": instance.witness,
                });
                let truth_path = a.out.join(format!("instance_{}_truth.json", instance.index));
                std::fs::write(
                    &truth_path,
                    serde_json::to_string_pretty(&truth_receipt).unwrap() + "\n",
                )
                .map_err(|e| e.to_string())?;
                instance_receipts.push(json!({
                    "index": instance.index,
                    "class": instance.class.as_str(),
                    "ir_file": ir_path.display().to_string(),
                    "truth_file": truth_path.display().to_string(),
                    "fp2_candidates": truth.candidates,
                    "projected_models": truth.model_keys.len(),
                }));
            }
            Ok(json!({
                "schema_version": 1,
                "operation": "fp-m3-ir-census",
                "status": "checks_passed",
                "kind": "fp_m3_census_receipt/v1",
                "class": class.as_str(),
                "prime": a.prime,
                "count": instances.len(),
                "out": a.out.display().to_string(),
                "instances": instance_receipts,
            }))
        }
    }
}

// ---------------------------------------------------------------------------
// Unit tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::prime_fp_trail_truth::{canonical_ir, make_fixture};

    /// Round-trip + validation on the landed p=7 parity fixture.
    #[test]
    fn typed_ir_round_trip_parity_fixture() {
        let fixture = make_fixture(7).expect("p=7 fixture");
        let ir_text = canonical_ir(&fixture);
        let ir = TypedIr::parse(&ir_text).expect("parse");
        ir.validate().expect("validate");
        assert_eq!(ir.emit(), ir_text, "re-emit must be byte-identical");
        assert_eq!(ir.p, 7);
        assert_eq!(ir.group_order, 13);
        assert_eq!(ir.windows.iter().map(|w| w.len()).collect::<Vec<_>>(), vec![3, 2, 2]);
    }

    #[test]
    fn typed_ir_rejects_malformed() {
        let fixture = make_fixture(7).expect("p=7 fixture");
        let good = canonical_ir(&fixture);
        // magic
        assert!(TypedIr::parse("not-the-magic\n").is_err());
        // missing key
        let missing: String = good
            .lines()
            .filter(|l| !l.starts_with("group_order="))
            .collect::<Vec<_>>()
            .join("\n");
        assert!(TypedIr::parse(&missing).is_err());
        // duplicate key
        let dup = format!("{good}p=9\n");
        assert!(TypedIr::parse(&dup).is_err());
        // bad encoding identity
        let bad_id = good.replace(
            "exactly_one=sinz-sequential-plus-at-least-one",
            "exactly_one=other",
        );
        assert!(TypedIr::parse(&bad_id).is_err());
        // unknown key
        let unknown = format!("{good}extra=1\n");
        assert!(TypedIr::parse(&unknown).is_err());
        // overlapping windows -> validate fails
        let mut overlap = fixture.clone();
        overlap.windows[1][0] = overlap.windows[0][0];
        let overlap_ir = TypedIr {
            p: 7,
            a: 0,
            b: 3,
            group_order: 13,
            target: (4, 2),
            windows: overlap.windows.clone(),
        };
        assert!(overlap_ir.validate().is_err());
    }

    /// Census determinism + class semantics: planted witnesses replay to the
    /// target; natural instances validate; exact-UNSAT instances have empty
    /// model sets; same seed -> same instances.
    #[test]
    fn census_classes_at_dev_primes() {
        for prime in [7u64, 11, 61] {
            // planted
            let (planted, manifest) =
                generate_class(InstanceClass::Planted, prime, 2, Some(12345)).expect("planted");
            assert_eq!(planted.len(), 2);
            assert!(manifest["child_seed_rule"].is_string());
            for instance in &planted {
                let witness = instance.witness.clone().expect("witness");
                assert_eq!(witness.len(), 3);
                let curve = Curve::new(prime, instance.ir.a, instance.ir.b);
                let mut sum = Point {
                    infinity: true,
                    x: crate::cryptanalysis::prime_fp_trail_truth::Fp2 { a: 0, b: 0 },
                    y: crate::cryptanalysis::prime_fp_trail_truth::Fp2 { a: 0, b: 0 },
                };
                for (x, y) in &witness {
                    let pt = Point {
                        infinity: false,
                        x: crate::cryptanalysis::prime_fp_trail_truth::Fp2 { a: *x, b: 0 },
                        y: crate::cryptanalysis::prime_fp_trail_truth::Fp2 { a: *y, b: 0 },
                    };
                    assert!(curve.on_curve(&pt), "witness point off curve");
                    sum = curve.add(sum, pt).expect("witness sum");
                }
                assert_eq!(
                    (sum.x.a, sum.y.a),
                    instance.ir.target,
                    "planted witness must replay to the target"
                );
                // determinism
                let again = generate_one(InstanceClass::Planted, prime, instance.child_seed)
                    .expect("determinism");
                assert_eq!(again.ir.emit(), instance.ir.emit());
            }
            // natural
            let (natural, _) =
                generate_class(InstanceClass::Natural, prime, 2, Some(12345)).expect("natural");
            for instance in &natural {
                instance.ir.validate().expect("natural instance validates");
                assert!(instance.witness.is_none());
            }
            // exact-UNSAT
            let (unsat, _) = generate_class(InstanceClass::ExactUnsat, prime, 1, Some(12345))
                .expect("exact-unsat");
            for instance in &unsat {
                instance.ir.validate().expect("exact-unsat validates");
                let curve = Curve::new(prime, instance.ir.a, instance.ir.b);
                let target = Point {
                    infinity: false,
                    x: crate::cryptanalysis::prime_fp_trail_truth::Fp2 {
                        a: instance.ir.target.0,
                        b: 0,
                    },
                    y: crate::cryptanalysis::prime_fp_trail_truth::Fp2 {
                        a: instance.ir.target.1,
                        b: 0,
                    },
                };
                let truth =
                    exhaustive_models_for(&curve, &instance.ir.windows, &target).expect("truth");
                assert!(truth.model_keys.is_empty(), "exact-UNSAT must have no models");
                assert!(truth.two_window_parity);
            }
        }
    }

    #[test]
    fn seed_manifest_is_deterministic() {
        let (_, m1) = generate_class(InstanceClass::Natural, 61, 2, None).expect("census");
        let (_, m2) = generate_class(InstanceClass::Natural, 61, 2, None).expect("census");
        assert_eq!(m1, m2, "same dev seed -> same manifest");
        assert_eq!(m1["base_seed_source"], "dev-fnv1a");
    }
}
