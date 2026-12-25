//! Native replay for the bounded crypto-to-cryptanalysis source mirror.

use clap::Parser;
use cryptanalysis_suite::hash::sha256;
use serde::Deserialize;
use std::collections::BTreeSet;
use std::fs;
use std::path::{Component, Path, PathBuf};
use std::process::{Command, ExitCode};

const SCHEMA_VERSION: &str = "hyperelliptic-cover-source-parity/v3";
const BINARY_ADAPTER_MODE: &str = "binary_module_rustdoc_adapter";
const BINARY_ADAPTER_VERSION: &str =
    "unlinked-private-field-helper-unrelated-module-omission-and-wide-order-rho-exports/v3";
const BINARY_HCDLP_SUCCESSOR_MODE: &str = "binary_hcdlp_wide_order_successor";
const BINARY_HCDLP_SUCCESSOR_VERSION: &str = "wide-order-rho-custody/v1";
const PRIME_MODULE_ADAPTER_MODE: &str = "prime_module_operation_pricing_omission";
const PRIME_MODULE_ADAPTER_VERSION: &str =
    "operation-pricing-extension-field-omission-and-word-size-rational-cover/v2";
const DOMAIN_BINDING_MODE: &str = "selected_domain_binding";
const DOMAIN_BINDING_VERSION: &str = "coefficient-field-equality/v1";

#[derive(Parser, Debug)]
#[command(name = "hyperelliptic-source-parity")]
#[command(about = "Verify the recorded crypto-to-cryptanalysis source mirror")]
struct Cli {
    /// Optional crypto checkout used to recheck source hashes and parity.
    #[arg(long, value_name = "PATH")]
    crypto_root: Option<PathBuf>,
}

#[derive(Debug, Deserialize)]
struct Manifest {
    schema_version: String,
    source_repository: String,
    source_branch: String,
    source_implementation_commit: String,
    source_baseline_commit: String,
    captured_at: String,
    files: Vec<FileRecord>,
}

#[derive(Clone, Debug, Deserialize)]
struct FileRecord {
    source_commit: String,
    source_path: PathBuf,
    mirror_path: PathBuf,
    source_sha256: String,
    mirror_sha256: String,
    mode: String,
    #[serde(default)]
    adapter_version: Option<String>,
    #[serde(default)]
    required_fragments: Vec<String>,
    #[serde(default)]
    source_required_fragments: Vec<String>,
    #[serde(default)]
    mirror_required_fragments: Vec<String>,
}

fn digest(data: &[u8]) -> String {
    hex::encode(sha256(data))
}

fn replace_all(data: &[u8], needle: &[u8], replacement: &[u8]) -> Vec<u8> {
    debug_assert!(!needle.is_empty());
    let mut output = Vec::with_capacity(data.len());
    let mut offset = 0;
    while let Some(relative) = data[offset..]
        .windows(needle.len())
        .position(|candidate| candidate == needle)
    {
        let start = offset + relative;
        output.extend_from_slice(&data[offset..start]);
        output.extend_from_slice(replacement);
        offset = start + needle.len();
    }
    output.extend_from_slice(&data[offset..]);
    output
}

fn binary_module_adapter(data: &[u8]) -> Vec<u8> {
    let normalized = replace_all(data, b"[`f2m::karatsuba_mul`]", b"`f2m::karatsuba_mul`");
    let normalized = replace_all(&normalized, b"[`f2m::flt_inverse`]", b"`f2m::flt_inverse`");
    let normalized = replace_all(&normalized, b"pub mod efd;\n", b"");
    let normalized = replace_all(&normalized, b"pub mod operation_tally;\n", b"");
    let normalized = replace_all(&normalized, b"pub mod trace_zero;\n", b"");
    let normalized = replace_all(
        &normalized,
        b"pub use trace_zero::{\n    TraceZeroAffineMode, TraceZeroAffineSystem, TraceZeroCoordinates, TraceZeroError,\n    TraceZeroFactorBase, TraceZeroKummerMode, TraceZeroKummerSystem, TraceZeroSubspaceProfile,\n    TraceZeroVariety,\n};\n",
        b"",
    );
    replace_all(
        &normalized,
        b"    hcdlp_bsgs, hcdlp_bsgs_counted, hcdlp_pollard_rho, hcdlp_pollard_rho_counted, HcdlpGroupOps,\n    HcdlpSolveOutcome, HyperellipticCurve, HyperellipticError, MumfordDivisor,\n",
        b"    hcdlp_bsgs, hcdlp_bsgs_counted, hcdlp_pollard_rho, hcdlp_pollard_rho_counted,\n    hcdlp_pollard_rho_with_max_steps, hcdlp_rho_default_max_steps, HcdlpGroupOps,\n    HcdlpSolveOutcome, HyperellipticCurve, HyperellipticError, MumfordDivisor,\n",
    )
}

fn prime_module_adapter(data: &[u8]) -> Vec<u8> {
    let normalized = replace_all(
        data,
        "//! - [`curve::HyperellipticCurveP`] — `C : y² = f(x)` over a checked odd\n\
//!   modulus, with `f` monic and squarefree of exact degree `2g+1`. The\n\
//!   one-infinity backend is deterministic through 64 bits and retains a\n\
//!   cached probable-prime screen for wider moduli.\n"
            .as_bytes(),
        "//! - [`curve::HyperellipticCurveP`] — `C : y² = f(x)` over a checked odd\n\
//!   modulus, with `f` monic and squarefree of exact degree `2g+1`. The\n\
//!   one-infinity backend accepts only proved word-sized primes (`p <= u64`);\n\
//!   wider moduli return structured `UnsupportedPrimeModulusSize`.\n"
            .as_bytes(),
    );
    let normalized = replace_all(
        &normalized,
        "//! - [`extension_field::QuadraticField`],\n\
//!   [`balanced_k2::SplitHyperellipticCurveK2`], and\n\
//!   [`cover_transfer_k2::QuadraticCoverK2`] — exact recorded polynomial-basis\n\
//!   `GF(p^2)` arithmetic, a distinct balanced split-sextic Jacobian backend,\n\
//!   and degree-two pullback/pushforward maps.  The basis is never changed or\n\
//!   inferred from the field cardinality, and higher extension degrees remain\n\
//!   fail-closed.\n"
            .as_bytes(),
        b"",
    );
    let normalized = replace_all(
        &normalized,
        "//! - [`rational_cover::PrimeGenus3QuadraticCoverP`] — checked geometry for\n\
//!   the odd-prime degree-two rational pullback with a monic degree-seven,\n\
//!   one-infinity genus-three source.  This constructor does not promote the\n\
//!   existing bounded point pullback into an arbitrary-class pushforward or\n\
//!   subgroup certificate.\n"
            .as_bytes(),
        "//! - [`rational_cover::PrimeGenus3QuadraticCoverP`] — checked geometry for\n\
//!   the odd-prime degree-two rational pullback with a monic degree-seven,\n\
//!   one-infinity genus-three source.  In this mirror the one-infinity\n\
//!   backend keeps this constructor at `p <= u64`; the producer's wider\n\
//!   strict `psi_13` admission is not mirrored.  This constructor does not\n\
//!   promote the existing bounded point pullback into an arbitrary-class\n\
//!   pushforward or subgroup certificate.\n"
            .as_bytes(),
    );
    let normalized = replace_all(
        &normalized,
        "//!   of genus two over checked odd prime fields; [`balanced_k2`] provides the\n\
//!   corresponding exact-basis implementation only for admitted quadratic\n\
//!   extensions. Non-split infinity, extension degrees other than two, and\n\
//!   higher-genus even-degree models remain unsupported.\n"
            .as_bytes(),
        "//!   of genus two over checked odd prime fields.  Extension fields,\n\
//!   non-split infinity, and higher-genus even-degree models remain\n\
//!   unsupported.\n"
            .as_bytes(),
    );
    let normalized = replace_all(&normalized, b"pub mod balanced_k2;\n", b"");
    let normalized = replace_all(&normalized, b"pub mod cover_transfer_k2;\n", b"");
    let normalized = replace_all(&normalized, b"pub mod extension_field;\n", b"");
    let normalized = replace_all(&normalized, b"pub mod ops;\n", b"");
    let normalized = replace_all(
        &normalized,
        b"pub use balanced_k2::{\n    BalancedDivisorK2, BalancedK2Error, SplitHyperellipticCurveK2,\n    MAX_BALANCED_K2_ENUMERATION_ORDER,\n};\n",
        b"",
    );
    let normalized = replace_all(
        &normalized,
        b"pub use cover_transfer_k2::{\n    QuadraticCoverK2, QuadraticCoverK2Error, QuadraticEllipticPointK2,\n    QuadraticPullPushCertificateK2, QuadraticPushPullCertificateK2,\n    QuadraticSubgroupTransferStatusK2,\n};\n",
        b"",
    );
    let normalized = replace_all(
        &normalized,
        b"pub use extension_field::{QuadraticElement, QuadraticField, QuadraticFieldError, QuadraticPoly};\n",
        b"",
    );
    let normalized = replace_all(
        &normalized,
        b"pub(crate) use rational_cover::genus3_quadratic_source_coefficients;\n",
        b"",
    );
    replace_all(
        &normalized,
        b"pub use rational_cover::{\n    PrimeGenus3DegreeSeparabilityWitness, PrimeGenus3GeometryCertificate,\n    PrimeGenus3LocalValuationWitness, PrimeGenus3QuadraticCoverError, PrimeGenus3QuadraticCoverP,\n    PrimeGenus3SourcePointP,\n};\n",
        b"pub use rational_cover::{\n    PrimeGenus3DegreeSeparabilityWitness, PrimeGenus3GeometryCertificate,\n    PrimeGenus3LocalValuationWitness, PrimeGenus3QuadraticCoverError, PrimeGenus3QuadraticCoverP,\n    PrimeGenus3SourcePointP,\n};\n\n#[cfg(test)]\nmod rational_cover_mirror_tests {\n    use super::*;\n    use num_bigint::BigUint;\n\n    #[test]\n    fn rational_cover_retains_word_size_source_boundary() {\n        let p = BigUint::parse_bytes(b\"5902977611310272157103\", 10).unwrap();\n        assert_eq!(\n            PrimeGenus3QuadraticCoverP::try_new(\n                p,\n                BigUint::from(1u32),\n                BigUint::from(1u32),\n                BigUint::from(1u32),\n            )\n            .unwrap_err(),\n            PrimeGenus3QuadraticCoverError::Source(\n                PrimeHyperellipticError::UnsupportedPrimeModulusSize {\n                    maximum_bits: MAX_CHECKED_PRIME_BITS,\n                }\n            )\n        );\n    }\n}\n",
    )
}

fn is_lower_hex(value: &str, length: usize) -> bool {
    value.len() == length
        && value
            .bytes()
            .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
}

fn is_relative_file_path(path: &Path) -> bool {
    !path.as_os_str().is_empty()
        && path
            .components()
            .all(|component| matches!(component, Component::Normal(_) | Component::CurDir))
}

fn validate_manifest(manifest: &Manifest, errors: &mut Vec<String>) {
    if manifest.schema_version != SCHEMA_VERSION {
        errors.push(format!(
            "unsupported schema_version {:?}; expected {SCHEMA_VERSION:?}",
            manifest.schema_version
        ));
    }
    if manifest.source_repository.is_empty() {
        errors.push("source_repository must not be empty".to_string());
    }
    if manifest.source_branch.is_empty() {
        errors.push("source_branch must not be empty".to_string());
    }
    for (field, value) in [
        (
            "source_implementation_commit",
            manifest.source_implementation_commit.as_str(),
        ),
        (
            "source_baseline_commit",
            manifest.source_baseline_commit.as_str(),
        ),
    ] {
        if !is_lower_hex(value, 40) {
            errors.push(format!(
                "{field} must be a 40-character lowercase hex commit"
            ));
        }
    }
    if manifest.captured_at.is_empty() {
        errors.push("captured_at must not be empty".to_string());
    }
    if manifest.files.is_empty() {
        errors.push("files must contain at least one parity record".to_string());
    }

    let mut sources = BTreeSet::new();
    let mut mirrors = BTreeSet::new();
    for record in &manifest.files {
        let mirror = record.mirror_path.display();
        if !is_lower_hex(&record.source_commit, 40) {
            errors.push(format!(
                "{mirror}: source_commit must be a 40-character lowercase hex commit"
            ));
        }
        if !is_relative_file_path(&record.source_path) {
            errors.push(format!(
                "{}: source_path must stay within the crypto checkout",
                record.source_path.display()
            ));
        }
        if !is_relative_file_path(&record.mirror_path) {
            errors.push(format!(
                "{mirror}: mirror_path must stay within the cryptanalysis checkout"
            ));
        }
        if !sources.insert(record.source_path.clone()) {
            errors.push(format!(
                "{}: duplicate source_path",
                record.source_path.display()
            ));
        }
        if !mirrors.insert(record.mirror_path.clone()) {
            errors.push(format!("{mirror}: duplicate mirror_path"));
        }
        if !is_lower_hex(&record.source_sha256, 64) {
            errors.push(format!("{mirror}: source_sha256 must be lowercase SHA-256"));
        }
        if !is_lower_hex(&record.mirror_sha256, 64) {
            errors.push(format!("{mirror}: mirror_sha256 must be lowercase SHA-256"));
        }

        match record.mode.as_str() {
            "exact" => {
                if record.adapter_version.is_some()
                    || !record.required_fragments.is_empty()
                    || !record.source_required_fragments.is_empty()
                    || !record.mirror_required_fragments.is_empty()
                {
                    errors.push(format!(
                        "{mirror}: exact records cannot declare adapter metadata"
                    ));
                }
                if record.source_sha256 != record.mirror_sha256 {
                    errors.push(format!("{mirror}: exact manifest hashes disagree"));
                }
            }
            BINARY_ADAPTER_MODE => {
                if record.adapter_version.as_deref() != Some(BINARY_ADAPTER_VERSION) {
                    errors.push(format!(
                        "{mirror}: unsupported binary-module adapter version {:?}",
                        record.adapter_version
                    ));
                }
                if !record.required_fragments.is_empty()
                    || !record.source_required_fragments.is_empty()
                    || !record.mirror_required_fragments.is_empty()
                {
                    errors.push(format!(
                        "{mirror}: binary-module adapter cannot declare required_fragments"
                    ));
                }
            }
            BINARY_HCDLP_SUCCESSOR_MODE => {
                if record.adapter_version.as_deref() != Some(BINARY_HCDLP_SUCCESSOR_VERSION) {
                    errors.push(format!(
                        "{mirror}: unsupported binary-HCDLP successor version {:?}",
                        record.adapter_version
                    ));
                }
                if !record.required_fragments.is_empty() {
                    errors.push(format!(
                        "{mirror}: binary-HCDLP successor uses source/mirror-specific fragments"
                    ));
                }
                if record.source_required_fragments.is_empty()
                    || record.mirror_required_fragments.is_empty()
                {
                    errors.push(format!(
                        "{mirror}: binary-HCDLP successor needs source and mirror fragments"
                    ));
                }
                if record
                    .source_required_fragments
                    .iter()
                    .chain(&record.mirror_required_fragments)
                    .any(String::is_empty)
                {
                    errors.push(format!(
                        "{mirror}: binary-HCDLP successor fragments must not be empty"
                    ));
                }
            }
            PRIME_MODULE_ADAPTER_MODE => {
                if record.adapter_version.as_deref() != Some(PRIME_MODULE_ADAPTER_VERSION) {
                    errors.push(format!(
                        "{mirror}: unsupported prime-module adapter version {:?}",
                        record.adapter_version
                    ));
                }
                if !record.required_fragments.is_empty()
                    || !record.source_required_fragments.is_empty()
                    || !record.mirror_required_fragments.is_empty()
                {
                    errors.push(format!(
                        "{mirror}: prime-module adapter cannot declare required_fragments"
                    ));
                }
            }
            DOMAIN_BINDING_MODE => {
                if record.adapter_version.as_deref() != Some(DOMAIN_BINDING_VERSION) {
                    errors.push(format!(
                        "{mirror}: unsupported domain-binding adapter version {:?}",
                        record.adapter_version
                    ));
                }
                if record.required_fragments.is_empty() {
                    errors.push(format!(
                        "{mirror}: selected-domain binding needs required_fragments"
                    ));
                }
                if record.required_fragments.iter().any(String::is_empty) {
                    errors.push(format!(
                        "{mirror}: selected-domain fragments must not be empty"
                    ));
                }
                if !record.source_required_fragments.is_empty()
                    || !record.mirror_required_fragments.is_empty()
                {
                    errors.push(format!(
                        "{mirror}: selected-domain binding cannot declare source/mirror-specific fragments"
                    ));
                }
            }
            mode => errors.push(format!("{mirror}: unsupported parity mode {mode:?}")),
        }
    }
}

fn read_recorded_file(path: &Path, errors: &mut Vec<String>) -> Option<Vec<u8>> {
    match fs::read(path) {
        Ok(data) => Some(data),
        Err(error) => {
            errors.push(format!("read {}: {error}", path.display()));
            None
        }
    }
}

fn read_source_revision(
    crypto_root: &Path,
    record: &FileRecord,
    errors: &mut Vec<String>,
) -> Option<Vec<u8>> {
    let source_path = record.source_path.to_string_lossy().replace('\\', "/");
    let revision_path = format!("{}:{source_path}", record.source_commit);
    let output = match Command::new("git")
        .arg("-C")
        .arg(crypto_root)
        .arg("show")
        .arg(&revision_path)
        .output()
    {
        Ok(output) => output,
        Err(error) => {
            errors.push(format!(
                "run git for {} at {}: {error}",
                record.source_path.display(),
                record.source_commit
            ));
            return None;
        }
    };
    if !output.status.success() {
        let stderr = String::from_utf8_lossy(&output.stderr);
        errors.push(format!(
            "read {} at {} from {}: {}",
            record.source_path.display(),
            record.source_commit,
            crypto_root.display(),
            stderr.trim()
        ));
        return None;
    }
    Some(output.stdout)
}

fn contains(haystack: &[u8], needle: &[u8]) -> bool {
    !needle.is_empty()
        && haystack
            .windows(needle.len())
            .any(|window| window == needle)
}

fn verify_pair(
    record: &FileRecord,
    source_data: &[u8],
    mirror_data: &[u8],
    errors: &mut Vec<String>,
) {
    let mirror = record.mirror_path.display();
    match record.mode.as_str() {
        "exact" => {
            if source_data != mirror_data {
                errors.push(format!("{mirror}: bytes differ from crypto source"));
            }
        }
        BINARY_ADAPTER_MODE => {
            if binary_module_adapter(source_data) != mirror_data {
                errors.push(format!("{mirror}: unexpected adapter difference"));
            }
        }
        BINARY_HCDLP_SUCCESSOR_MODE => {
            for fragment in &record.source_required_fragments {
                if !contains(source_data, fragment.as_bytes()) {
                    errors.push(format!(
                        "{mirror}: source is missing reviewed predecessor fragment {fragment:?}"
                    ));
                }
            }
            for fragment in &record.mirror_required_fragments {
                if !contains(mirror_data, fragment.as_bytes()) {
                    errors.push(format!(
                        "{mirror}: mirror is missing reviewed wide-order successor fragment {fragment:?}"
                    ));
                }
            }
        }
        PRIME_MODULE_ADAPTER_MODE => {
            if prime_module_adapter(source_data) != mirror_data {
                errors.push(format!(
                    "{mirror}: unexpected prime-module adapter difference"
                ));
            }
        }
        DOMAIN_BINDING_MODE => {
            for fragment in &record.required_fragments {
                let encoded = fragment.as_bytes();
                if !contains(source_data, encoded) || !contains(mirror_data, encoded) {
                    errors.push(format!(
                        "{mirror}: missing shared domain-binding fragment {fragment:?}"
                    ));
                }
            }
        }
        _ => {}
    }
}

fn verify_files(
    manifest: &Manifest,
    repository: &Path,
    crypto_root: Option<&Path>,
    errors: &mut Vec<String>,
) {
    for record in &manifest.files {
        if !is_relative_file_path(&record.mirror_path) {
            continue;
        }
        let mirror_path = repository.join(&record.mirror_path);
        let Some(mirror_data) = read_recorded_file(&mirror_path, errors) else {
            continue;
        };
        let mirror_digest = digest(&mirror_data);
        if mirror_digest != record.mirror_sha256 {
            errors.push(format!(
                "{}: expected {}, got {mirror_digest}",
                record.mirror_path.display(),
                record.mirror_sha256
            ));
        }

        let Some(crypto_root) = crypto_root else {
            continue;
        };
        if !is_relative_file_path(&record.source_path) || !is_lower_hex(&record.source_commit, 40) {
            continue;
        }
        let Some(source_data) = read_source_revision(crypto_root, record, errors) else {
            continue;
        };
        let source_digest = digest(&source_data);
        if source_digest != record.source_sha256 {
            errors.push(format!(
                "{}: expected {}, got {source_digest}",
                record.source_path.display(),
                record.source_sha256
            ));
            continue;
        }
        verify_pair(record, &source_data, &mirror_data, errors);
    }
}

fn run(cli: &Cli) -> Result<String, Vec<String>> {
    let repository = Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .expect("suite Cargo manifest must have a repository parent");
    let manifest_path = repository
        .join("experiments")
        .join("hyperelliptic-cover-infrastructure")
        .join("source-parity.json");
    let manifest_bytes = fs::read(&manifest_path)
        .map_err(|error| vec![format!("read {}: {error}", manifest_path.display())])?;
    let manifest: Manifest = serde_json::from_slice(&manifest_bytes)
        .map_err(|error| vec![format!("parse {}: {error}", manifest_path.display())])?;

    let mut errors = Vec::new();
    validate_manifest(&manifest, &mut errors);
    verify_files(
        &manifest,
        repository,
        cli.crypto_root.as_deref(),
        &mut errors,
    );
    if errors.is_empty() {
        let qualifier = if cli.crypto_root.is_some() {
            " and crypto source"
        } else {
            ""
        };
        Ok(format!(
            "hyperelliptic mirror manifest{qualifier}: source bytes matched"
        ))
    } else {
        Err(errors)
    }
}

fn main() -> ExitCode {
    let cli = Cli::parse();
    match run(&cli) {
        Ok(message) => {
            println!("{message}");
            ExitCode::SUCCESS
        }
        Err(errors) => {
            for error in errors {
                eprintln!("error: {error}");
            }
            ExitCode::from(1)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn record(mode: &str) -> FileRecord {
        FileRecord {
            source_commit: "0".repeat(40),
            source_path: "source.rs".into(),
            mirror_path: "mirror.rs".into(),
            source_sha256: "0".repeat(64),
            mirror_sha256: "0".repeat(64),
            mode: mode.to_string(),
            adapter_version: None,
            required_fragments: Vec::new(),
            source_required_fragments: Vec::new(),
            mirror_required_fragments: Vec::new(),
        }
    }

    #[test]
    fn binary_adapter_performs_only_the_declared_rewrites_and_omissions() {
        let source = b"//! [`f2m::karatsuba_mul`] x [`f2m::flt_inverse`] [other]\npub mod efd;\npub mod operation_tally;\npub mod trace_zero;\npub mod retained;\npub use trace_zero::{\n    TraceZeroAffineMode, TraceZeroAffineSystem, TraceZeroCoordinates, TraceZeroError,\n    TraceZeroFactorBase, TraceZeroKummerMode, TraceZeroKummerSystem, TraceZeroSubspaceProfile,\n    TraceZeroVariety,\n};\n";
        assert_eq!(
            binary_module_adapter(source),
            b"//! `f2m::karatsuba_mul` x `f2m::flt_inverse` [other]\npub mod retained;\n"
        );
    }

    #[test]
    fn binary_adapter_adds_only_the_reviewed_wide_order_exports() {
        let source = b"pub use hyperelliptic::{\n    hcdlp_bsgs, hcdlp_bsgs_counted, hcdlp_pollard_rho, hcdlp_pollard_rho_counted, HcdlpGroupOps,\n    HcdlpSolveOutcome, HyperellipticCurve, HyperellipticError, MumfordDivisor,\n};\n";
        assert_eq!(
            binary_module_adapter(source),
            b"pub use hyperelliptic::{\n    hcdlp_bsgs, hcdlp_bsgs_counted, hcdlp_pollard_rho, hcdlp_pollard_rho_counted,\n    hcdlp_pollard_rho_with_max_steps, hcdlp_rho_default_max_steps, HcdlpGroupOps,\n    HcdlpSolveOutcome, HyperellipticCurve, HyperellipticError, MumfordDivisor,\n};\n"
        );
    }

    #[test]
    fn binary_hcdlp_successor_checks_predecessor_and_successor_fragments() {
        let mut successor = record(BINARY_HCDLP_SUCCESSOR_MODE);
        successor.source_required_fragments = vec!["old bounded walk".into()];
        successor.mirror_required_fragments = vec!["wide scalar".into(), "scaled budget".into()];
        let mut errors = Vec::new();
        verify_pair(
            &successor,
            b"old bounded walk",
            b"wide scalar only",
            &mut errors,
        );
        assert_eq!(
            errors,
            ["mirror.rs: mirror is missing reviewed wide-order successor fragment \"scaled budget\""]
        );
    }

    #[test]
    fn prime_module_adapter_omits_only_unmirrored_modules() {
        let source = b"pub mod balanced;\npub mod balanced_k2;\npub mod cover_transfer;\npub mod cover_transfer_k2;\npub mod extension_field;\npub mod model_transfer;\npub mod normalized_cover_transfer;\npub mod ops;\npub mod rational_cover;\n";
        assert_eq!(
            prime_module_adapter(source),
            b"pub mod balanced;\npub mod cover_transfer;\npub mod model_transfer;\npub mod normalized_cover_transfer;\npub mod rational_cover;\n"
        );
    }

    #[test]
    fn prime_module_adapter_records_word_size_rational_cover_boundary() {
        let source = "//! - [`curve::HyperellipticCurveP`] — `C : y² = f(x)` over a checked odd\n\
//!   modulus, with `f` monic and squarefree of exact degree `2g+1`. The\n\
//!   one-infinity backend is deterministic through 64 bits and retains a\n\
//!   cached probable-prime screen for wider moduli.\n\
//! - [`rational_cover::PrimeGenus3QuadraticCoverP`] — checked geometry for\n\
//!   the odd-prime degree-two rational pullback with a monic degree-seven,\n\
//!   one-infinity genus-three source.  This constructor does not promote the\n\
//!   existing bounded point pullback into an arbitrary-class pushforward or\n\
//!   subgroup certificate.\n\
pub(crate) use rational_cover::genus3_quadratic_source_coefficients;\n\
pub use rational_cover::{\n\
\x20   PrimeGenus3DegreeSeparabilityWitness, PrimeGenus3GeometryCertificate,\n\
\x20   PrimeGenus3LocalValuationWitness, PrimeGenus3QuadraticCoverError, PrimeGenus3QuadraticCoverP,\n\
\x20   PrimeGenus3SourcePointP,\n\
};\n";
        let adapted = prime_module_adapter(source.as_bytes());
        let adapted = std::str::from_utf8(&adapted).unwrap();
        assert!(adapted.contains("one-infinity backend accepts only proved word-sized primes"));
        assert!(adapted.contains("wider moduli return structured `UnsupportedPrimeModulusSize`"));
        assert!(adapted.contains("backend keeps this constructor at `p <= u64`"));
        assert!(
            adapted.contains("producer's wider\n//!   strict `psi_13` admission is not mirrored")
        );
        assert!(adapted.contains("fn rational_cover_retains_word_size_source_boundary()"));
        assert!(adapted.contains("PrimeHyperellipticError::UnsupportedPrimeModulusSize"));
        assert!(!adapted.contains("genus3_quadratic_source_coefficients"));
    }

    #[test]
    fn manifest_rejects_missing_per_file_source_revision() {
        let mut invalid = record("exact");
        invalid.source_commit.clear();
        let manifest = Manifest {
            schema_version: SCHEMA_VERSION.into(),
            source_repository: "https://example.invalid/source".into(),
            source_branch: "test".into(),
            source_implementation_commit: "0".repeat(40),
            source_baseline_commit: "0".repeat(40),
            captured_at: "test".into(),
            files: vec![invalid],
        };
        let mut errors = Vec::new();
        validate_manifest(&manifest, &mut errors);
        assert!(errors
            .iter()
            .any(|error| error.contains("source_commit must be a 40-character")));
    }

    #[test]
    fn missing_crypto_checkout_fails_closed() {
        let mut errors = Vec::new();
        assert!(read_source_revision(
            Path::new("definitely-missing-crypto-checkout"),
            &record("exact"),
            &mut errors,
        )
        .is_none());
        assert_eq!(errors.len(), 1);
        assert!(errors[0].contains("read source.rs at"));
    }

    #[test]
    fn exact_mode_rejects_a_byte_difference() {
        let mut errors = Vec::new();
        verify_pair(&record("exact"), b"same", b"different", &mut errors);
        assert_eq!(errors, ["mirror.rs: bytes differ from crypto source"]);
    }

    #[test]
    fn selected_binding_requires_every_fragment_on_both_sides() {
        let mut selected = record(DOMAIN_BINDING_MODE);
        selected.required_fragments = vec!["guard".into(), "test".into()];
        let mut errors = Vec::new();
        verify_pair(&selected, b"guard and test", b"guard only", &mut errors);
        assert_eq!(
            errors,
            ["mirror.rs: missing shared domain-binding fragment \"test\""]
        );
    }

    #[test]
    fn repository_paths_cannot_escape_the_checkout() {
        assert!(is_relative_file_path(Path::new("suite/src/file.rs")));
        assert!(!is_relative_file_path(Path::new("../outside")));
        assert!(!is_relative_file_path(Path::new("/absolute")));
    }

    #[test]
    fn invalid_record_paths_are_not_read() {
        let mut invalid = record("exact");
        invalid.source_path = "../outside-source".into();
        invalid.mirror_path = "../outside-mirror".into();
        let manifest = Manifest {
            schema_version: SCHEMA_VERSION.into(),
            source_repository: "https://example.invalid/source".into(),
            source_branch: "test".into(),
            source_implementation_commit: "0".repeat(40),
            source_baseline_commit: "0".repeat(40),
            captured_at: "test".into(),
            files: vec![invalid],
        };
        let mut errors = Vec::new();
        verify_files(
            &manifest,
            Path::new("missing-repository"),
            Some(Path::new("missing-crypto")),
            &mut errors,
        );
        assert!(errors.is_empty());
    }
}
