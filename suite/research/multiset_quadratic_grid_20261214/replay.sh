#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
(cd ../../.. && sha256sum -c suite/research/multiset_quadratic_grid_20261214/parent.sha256)
tmp=$(mktemp -d)
trap 'find "$tmp" -depth -delete' EXIT
build=(exp build --)
compute=(exp compute --)
if [[ ${GITHUB_ACTIONS:-} == true ]];then build=(); compute=(); fi
parent=../multiset_ambient_20261214
d="$tmp/export"
mkdir "$d"
for name in ambient append;do
    "${build[@]}" rustc --edition 2021 -O -C overflow-checks=yes "$name.rs" -o "$tmp/$name"
    "${compute[@]}" "$tmp/$name" "$d"
done
"${compute[@]}" python3 -B pack.py "$d"
"${build[@]}" g++ -std=c++17 -O3 -Wall -Wextra reduce.cpp -o "$tmp/reduce"
"${compute[@]}" "$tmp/reduce" "$d" emit 0
"${compute[@]}" "$tmp/reduce" "$d" rank 0
(cd "$d";sha256sum ambient.json map.bin constraints.json costs.csv rows.bin ranks.csv) | diff -u outputs.sha256 -
"${build[@]}" g++ -std=c++17 -Wall -Wextra -O3 verify.cpp -o "$d/verify"
"${compute[@]}" python3 -B test_quadratic_grid.py "$d"
cat "$d/summary.csv"
if [[ -n ${1:-} ]];then
    mkdir "$1"
    cp "$d"/{ambient.json,map.bin,constraints.json,costs.csv,rows.bin,ranks.csv,summary.csv} "$1/"
fi
