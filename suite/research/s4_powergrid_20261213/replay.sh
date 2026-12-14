#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d)
trap 'find "$tmp" -depth -delete' EXIT
build=(exp build --)
compute=(exp compute --)
if [[ ${GITHUB_ACTIONS:-} == true ]];then build=(); compute=(); fi
"${build[@]}" rustc --edition 2021 -O -C overflow-checks=yes main.rs -o "$tmp/direct"
for w in {1..13};do
    for t in 0 1 7;do
        m=$(((1<<w)-1))
        p="$tmp/$m-$t"
        "${compute[@]}" "$tmp/direct" "$m" "$t" "$p.table" "$p.cert" >"$p.stats"
    done
done
"${compute[@]}" python3 check.py "$tmp"
(cd "$tmp";cat costs.csv;sha256sum costs.csv)
