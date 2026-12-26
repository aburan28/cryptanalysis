#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
sha256sum -c --quiet inputs.sha256
(cd ../s4_grid_boundary_20261212 && sha256sum -c --quiet inputs.sha256)
(cd ../s4_rank_profile_20261212/baseline && sha256sum -c --quiet basis.sha256)
build=()
run=()
if command -v exp >/dev/null; then
    build=(exp build --)
    run=(exp compute --)
fi
flags=(--edition 2021 -Dwarnings -C overflow-checks=yes -C codegen-units=1)
"${build[@]}" rustc "${flags[@]}" --test main.rs -o "$tmp/tests"
"${build[@]}" "$tmp/tests" --test-threads=1
if [[ ${1:-} == --test ]]; then exit 0; fi
"${build[@]}" rustc "${flags[@]}" -C opt-level=1 main.rs -o "$tmp/panel"
"${run[@]}" "$tmp/panel" >"$tmp/results.tsv" 2>"$tmp/stages.tsv" || {
    tail -16 "$tmp/stages.tsv" | cut -c1-180 >&2
    exit 1
}
case "${1:-}" in
    --record)
        test ! -e results.tsv && test ! -e stages.tsv || { echo "Already recorded" >&2; exit 2; }
        cp "$tmp"/*.tsv . ;;
    "")
        cmp "$tmp/results.tsv" results.tsv
        cmp "$tmp/stages.tsv" stages.tsv ;;
    *) echo 'Usage: ./verify.sh [--test | --record]' >&2; exit 2 ;;
esac
echo 'All coefficient, evaluation and stage comparisons passed.'
