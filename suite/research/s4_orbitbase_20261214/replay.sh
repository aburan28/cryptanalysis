#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d)
trap 'find "$tmp" -depth -delete' EXIT
build=(exp build --)
compute=(exp compute --)
if [[ ${GITHUB_ACTIONS:-} == true ]];then build=(); compute=(); fi
for name in main panel;do
    "${build[@]}" rustc --edition 2021 -O -C overflow-checks=yes "$name.rs" -o "$tmp/$name"
done
"${compute[@]}" "$tmp/main" 2 1,1 0,1,2,3 '1,0,0,1;0,0,0,2' >"$tmp/example";head -1 "$tmp/example"
"${compute[@]}" "$tmp/panel" "$tmp"
(cd "$tmp";sha256sum dims.csv) | diff -u <(grep '  dims.csv$' ../s4_allsets_20261213/outputs.sha256) -
(cd "$tmp";sha256sum cases.csv dims.csv;head -4 cases.csv;tail -2 cases.csv)
"${build[@]}" rustc --edition 2021 --test -O -C overflow-checks=yes modular.rs -o "$tmp/modular"
"${compute[@]}" "$tmp/modular"
"${compute[@]}" python3 summary.py "$tmp"
(cd "$tmp";cat sizes.csv;sha256sum sizes.csv)
