#!/bin/sh
set -eu
DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
exec "$DIR/../native/target/release/l1m1-quenched-sidon" --otto-arm "$1"
