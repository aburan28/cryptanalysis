#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
sha256sum -c --quiet inputs.sha256
(cd ../s4_rank_profile_20261212/baseline && sha256sum -c --quiet basis.sha256)
build=()
run=()
if command -v exp >/dev/null; then
    build=(exp build --)
    run=(exp compute --)
fi
flags=(--edition 2021 -Dwarnings -C overflow-checks=yes)
"${build[@]}" rustc "${flags[@]}" --test main.rs -o "$tmp/tests"
"${build[@]}" "$tmp/tests" --test-threads=1
if [[ ${1:-} == --test ]]; then exit 0; fi
"${build[@]}" rustc "${flags[@]}" -O main.rs -o "$tmp/panel"
"${run[@]}" "$tmp/panel" >"$tmp/results.tsv" 2>"$tmp/stages.tsv" || {
    tail -20 "$tmp/stages.tsv" >&2
    exit 1
}
for f in results stages; do
    awk -F '\t' '$3 !~ /^selected_/' "$tmp/$f.tsv" | cmp - "$f.tsv"
    awk -F '\t' 'NR==1 || $3 ~ /^selected_/' "$tmp/$f.tsv" >"$tmp/selected-$f.tsv"
done
case "${1:-}" in
    --record-selected)
        test ! -e selected-results.tsv && test ! -e selected-stages.tsv || { echo "Already recorded" >&2; exit 2; }
        cp "$tmp"/selected-*.tsv . ;;
    "")
        cmp "$tmp/selected-results.tsv" selected-results.tsv
        cmp "$tmp/selected-stages.tsv" selected-stages.tsv ;;
    *) echo 'Usage: ./verify.sh [--test | --record-selected]' >&2; exit 2 ;;
esac
echo 'Every coefficient, evaluation and reference stage matched.'
