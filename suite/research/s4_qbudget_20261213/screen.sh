#!/usr/bin/env bash
set -euo pipefail
mkdir -p "$1"/{screen,s4_double_20261213}
cp ../s4_double_20261213/points.rs "$1/s4_double_20261213/"
sed -n '1,3p; /^fn insert(/,/^fn main()/{ /^fn main()/!p; }' ../s4_nine_20261213/search.rs |sed '/^#!/d' >"$1/screen/span.inc"
cp screen.rs "$1/screen/"
xz -dc ../s4_qmin_20261213/results.csv.xz >"$1/screen/prior.csv"
cp mixed.rs screen.csv "$1/screen/"
cp squares.rs mixed.csv "$1/screen/"
cp early.rs squares.csv "$1/screen/"
