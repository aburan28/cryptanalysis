#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
(cd ../../.. && sha256sum -c suite/research/multiset_enrich_20261214/parent.sha256)
tmp=$(mktemp -d)
trap 'find "$tmp" -depth -delete' EXIT
build=(exp build --)
compute=(exp compute --)
if [[ ${GITHUB_ACTIONS:-} == true ]];then build=(); compute=(); fi
parent=../multiset_ambient_20261214
"$parent/replay.sh" "$tmp/export"
d="$tmp/export"
"${compute[@]}" python3 -B ../multiset_falls_20261214/pack.py "$d"
"${build[@]}" g++ -std=c++17 -O3 -Wall -Wextra enrich.cpp -o "$tmp/enrich"
"${compute[@]}" python3 -B design.py "$d" 0
diff -u list.json "$d/list.json"
"${compute[@]}" "$tmp/enrich" "$d" emit
"${compute[@]}" "$tmp/enrich" "$d" rank
"${compute[@]}" python3 -B select_list.py "$d" 0
(cd "$d";sha256sum list.json rows.bin ranks.csv cost.csv four.bin five.bin) | diff -u outputs.sha256 -
for file in four.bin five.bin;do
    (cd "$d";sha256sum "$file") | diff -u <(sed -n "s/kernels.bin/$file/p" ../multiset_falls_20261214/outputs.sha256) -
done
"${build[@]}" rustc --edition 2021 -O -C overflow-checks=yes verify.rs -o "$d/verify"
"${compute[@]}" python3 -B test_enrich.py "$d"
cat "$d/summary.csv"
if [[ -n ${1:-} ]];then
    mkdir "$1"
    cp "$d"/{list.json,rows.bin,ranks.csv,cost.csv,summary.csv,four.bin,five.bin} "$1/"
fi
