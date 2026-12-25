#!/bin/sh
set -eu
ARM="$1"
exec "$(dirname "$0")/../native/target/release/threeway" --otto-arm "$ARM" --seed "$OTTO_SEED" > "$OTTO_METRICS"
