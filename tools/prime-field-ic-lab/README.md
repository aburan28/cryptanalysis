# prime-field-ic-lab

Shared Rust panel for toy prime-field ECDLP index-calculus candidates. It reads
the JSON reports emitted by the Rust `ic bench` binary (`src/bin/ic/bench.rs`),
extracts the counted IC cost `s` (IC work / sqrt(r)) and `log2_r`, fits

```
log2 s = (alpha - 1/2) log2 r + c
```

and writes a Markdown table plus a verdict. A win requires `alpha < 0.5` over at
least four sizes with every row verified against a known log.

## Usage

```sh
cargo run --release -- --bits 20,24,28,32 \
  --json-dir ../evidence --ic /path/to/ic --rerun --out ../RESULTS.md
```

Without `--rerun`, existing `auto<BITS>.json` reports are reused. The harness
does not collect targets itself; it consumes the `ic bench` page and keeps the
counted unit and the matched `rho.negation` reference unchanged.

## Status

The measured panel and the ranked checkpoint (no sub-rho win) are recorded in
`isogeny-labs/workspace` pull request #231:
<https://github.com/isogeny-labs/workspace/pull/231>.
