#!/bin/sh
set -eu
ARM="$1"
SEED="$2"
exec "$(dirname "$0")/../native/target/release/threeway" --otto-arm "$ARM" --seed "$SEED"
