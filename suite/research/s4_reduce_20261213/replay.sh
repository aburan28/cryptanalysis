#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d)
trap 'find "$tmp" -depth -delete' EXIT
build=(exp build --)
compute=(exp compute --)
if [[ ${GITHUB_ACTIONS:-} == true ]];then
    build=()
    compute=()
fi
compile(){
    "${build[@]}" rustc --edition=2021 -O -C overflow-checks=yes "$1" -o "$2"
}
run(){
    "${compute[@]}" "$@"
}
(
 cd ../s4_pair_20261213
 ../s4_blocks_20261213/prepare.sh "$tmp"
 compile "$tmp/build/main.rs" "$tmp/pair"
 run "$tmp/pair" >"$tmp/stream"
 (cd "$tmp"; sha256sum stream) |diff -u <(head -1 outputs.sha256) -
)
(
 cd ../s4_qbudget_20261213
 mkdir "$tmp/parent"
 ./prepare.sh "$tmp/parent"
 compile "$tmp/parent/build/main.rs" "$tmp/budget"
 run "$tmp/budget" >"$tmp/systems"
 (cd "$tmp"; sha256sum systems) |diff -u systems.sha256 -
)
(
 cd ../s4_affine_20261213
 run python3 construct.py "$tmp/systems" direct >"$tmp/direct.stream"
 (cd "$tmp"; sha256sum direct.stream) |diff -u <(head -1 streams.sha256) -
)
compile main.rs "$tmp/reduce"
run "$tmp/reduce" "$tmp/stream" "$tmp/direct.stream" "$tmp/forms" >"$tmp/counts.csv"
(cd "$tmp"; sha256sum forms counts.csv)
run python3 audit.py "$tmp/counts.csv" "$tmp/forms"
xz -c "$tmp/counts.csv"|base64

