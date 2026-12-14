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
parent=../s4_reduce_20261213
sed -n '4,19p;107,219p' "$parent/main.rs" >"$tmp/input.inc"
echo '}' >>"$tmp/input.inc"
cp main.rs ../s4_symbolic_20261213/cases.csv "$tmp/"
compile "$tmp/main.rs" "$tmp/reduce"
"${build[@]}" rustc --edition=2021 --test "$tmp/main.rs" -o "$tmp/tests"
run "$tmp/tests"
run "$tmp/reduce" "$tmp/stream" "$tmp/forms" compare >"$tmp/counts.csv"
(cd "$tmp";sha256sum forms)|diff -u <(head -1 "$parent/outputs.sha256") -
(cd "$tmp";sha256sum forms counts.csv)
xz -c "$tmp/counts.csv" |base64
