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
./build.sh "$tmp" panel
(cd "$tmp";run ./panel;sha256sum template grid.csv quartic.csv dims.csv)
for w in {1..13};do
    mask=$(( (1<<w)-1 ))
    for t in 0 7;do
        run "$tmp/emit" "$mask" "$t" "$tmp/$mask-$t.bin" >"$tmp/$mask-$t.stats"
    done
done
