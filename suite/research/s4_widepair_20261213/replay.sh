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
    "${build[@]}" rustc --edition=2021 -C opt-level=2 -C overflow-checks=yes "$@"
}
run(){
    "${compute[@]}" "$@"
}
mkdir -p "$tmp"/{build,s4_bucket_check_20261213}
cp ../s4_bucket_check_20261213/{main.rs,verify.rs} "$tmp/s4_bucket_check_20261213/"
sed -n '2,39p' ../s4_symbolic_20261213/algebra.rs >"$tmp/build/input.inc"
cp main.rs block.txt "$tmp/build/"
compile "$tmp/build/main.rs" -o "$tmp/wide"
run "$tmp/wide" "$tmp/rows" "$tmp/forms" >"$tmp/results.csv"
(cd "$tmp";sha256sum rows forms results.csv)
export OPENBLAS_NUM_THREADS=1
run python3 lift.py "$tmp"
run python3 audit.py "$tmp" >"$tmp/audit.csv"
(cd "$tmp";sha256sum audit.csv basis.npy section.npy kernel.npy)
xz -c "$tmp/audit.csv"|base64
run python3 trim.py |diff -u omit.txt -
run python3 lift.py "$tmp" 8191 0 "$tmp/example.npy"
(cd "$tmp";sha256sum example.npy)
echo RECORDS
xz -c "$tmp/results.csv" |base64
