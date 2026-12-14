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
../s4_blocks_20261213/prepare.sh "$tmp"
compile "$tmp/build/main.rs" -o "$tmp/main"
run "$tmp/main" >"$tmp/stream"
compile "$tmp/build/audit.rs" -o "$tmp/audit"
run "$tmp/audit" "$tmp/stream" >"$tmp/results.csv"
(cd "$tmp";sha256sum stream results.csv)
if [[ -n ${1:-} ]];then
    (set -o noclobber; cat "$tmp/stream" >"$1")
fi
