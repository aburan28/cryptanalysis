# A complementary cubic and its geometric kernel

[Two-page result](reports/report.pdf) · [Build history](reports/preparation.pdf) · [Qualification](reports/run-20261215T0608Z/qualification.pdf) · [Live queue](https://github.com/isogeny-labs/crypto/issues/3904)

On EC1P3Ccm19hf49aa6b9d975 over F7 the pullback δ along the complementary cubic has left inverse p₂ push. Applying these two maps to an input pair preserves and reflects the scalar relation. Pushing instead along the original cubic kills both images. The direct left inverse also means that this construction alone supplies no reason to expect a cheaper discrete logarithm. [pcc:unverified]

The [pre-execution derivation](DERIVATION.md) gives the formulas and the geometric argument. The [fixed controls](PROTOCOL.md) and [suite evaluator](../../suite/src/cryptanalysis/cm19/mod.rs) produced the following evidence.

| Check | Result | Record |
|---|---|---|
| Rational fibres and class sums | 11 inputs and 121 historical rows matched | [Six release tests](test-f/tests.stdout) |
| Split geometric kernel | Nine principal pairs and 72 negatives, including all witness coefficients for positives | [Complete CLI output](qualification/cli.stdout) |
| Existing split-model regression controls | Five passed separately | [Balanced tests](balanced/cm19-balanced.stdout) |
| Core Lean | Six coordinate identities and seven conditional group results | [Scope and assumptions](formal/PROOF_MAP.md) |

These are unsigned fixed-instance checks. The proof of properness and the Jacobian interpretation remain written mathematics. The formal statements require explicit hypotheses. No new PCC claim, solver timing, paid storage or independent certification. [pcc:unverified]

## Reproduction

From a hydrated checkout with a current task handoff, gate execution at the repository root. Use Rust 1.99.1 for the recorded release filters and Lean 4.34.1 for the focused proof gate.

```sh
export CHECKPOINT_TRANSPORT=git
scripts/checkpoint.sh gate
cd suite
cargo test --release --locked --lib --test icx cm19 -- --test-threads=1
cargo test --release --locked --lib prime_hyperelliptic::balanced -- --test-threads=1
cargo build --release --locked --bin ca-icx
timeout 120s prlimit --as=2147483648:2147483648 -- "${CARGO_TARGET_DIR:-target}/release/ca-icx" cm19-complement --json
cd ..
d=research/cm19_complement_20261215
bash tools/lean/proof-gate.sh --out "$(mktemp -d)" "$d/formal"
bash "$d/compare-lint.sh"
```

The [original invocation](qualification/cli.argv) used a separately hashed read-only copy of the release executable. The [digests](qualification/elf.sha256) identify local binaries. The [test](test-f/) and [CLI](qualification/) records retain their own source revisions. The figures use only recorded fields. In reports run `python3 figures.py` and `sh build.sh /tmp/cm19-new` with an unused output path.

## Failures and next checks

Builds [A](build-a/) and [B](build-b/) lacked tracked native dependencies. [C](build-c/) compiled and remained unexecuted. [D](strict-d/) failed strict lint and [E](test-e/) lacked a newly merged fixture. Rust 1.100.1 Clippy with warnings denied exited 101 on [base](stable-base/) and [feature](stable-head/). All 41 diagnostics match from the first error through EOF. Later targets remain unqualified. The comparison script checks this failure without suppressing warnings.

1. Test descent of principal-divisor certificates by conjugation against every raw witness. Preserve inconsistent systems.
2. Instantiate the formal hypotheses for the proper Jacobian maps. Keep the rational table separate from geometric torsion.
3. Evaluate complete same-target costs only with a controlled baseline and full construction charges. The original prime-field scalar problem remains open.
