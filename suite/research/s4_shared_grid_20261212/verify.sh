#!/usr/bin/env bash
# Compare deterministic output byte-for-byte, including the reported inversions.
set -euo pipefail
cd "$(dirname "$0")"
case "$*" in
    ""|--full) ;;
    *) echo "Usage: ./verify.sh [--full]" >&2; exit 2 ;;
esac
export RAYON_NUM_THREADS=1
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
rustfmt --edition 2021 --check compare.rs verify_grid.rs
rustc --edition=2021 -O -C overflow-checks=yes verify_grid.rs -o "$tmp/grid"
"$tmp/grid" | cmp - grid.tsv
echo "Grid rank and membership checks passed."
# Limit peak compiler memory for this large crate. Cargo resolves the in-tree F4 library.
run_example() {
    cargo run --quiet --locked --release --manifest-path ../../Cargo.toml \
        --config profile.release.package.cryptanalysis-suite.codegen-units=256 \
        --config profile.release.package.cryptanalysis-suite.opt-level=1 \
        --example s4_shared_grid -- "$@"
}
run_example --closure | cmp - closure.tsv
run_example --closure controls | cmp - closure-controls.tsv
run_example controls | cmp - controls.tsv
echo "All 14 closure certificates and six paired controls matched."
if [[ ${1:-} == --full ]]; then
    run_example | cmp - results.tsv
    echo "All paired widths matched."
else
    head -n 9 results.tsv > "$tmp/subset"
    run_example 5 6 7 8 | cmp - "$tmp/subset"
    echo "Paired widths 5 through 8 matched."
fi
