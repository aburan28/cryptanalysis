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
for attempt in {0..64};do
    "${compute[@]}" python3 -B design.py "$d" "$attempt"
    "${compute[@]}" "$tmp/enrich" "$d" emit
    "${compute[@]}" "$tmp/enrich" "$d" rank
    if "${compute[@]}" python3 -B select_list.py "$d" "$attempt";then break;fi
done
(cd "$d";sha256sum list.json rows.bin ranks.csv cost.csv four.bin five.bin)
cat "$d/list.json"
if [[ -n ${1:-} ]];then
    mkdir "$1"
    cp "$d"/{list.json,rows.bin,ranks.csv,cost.csv,four.bin,five.bin} "$1/"
fi
