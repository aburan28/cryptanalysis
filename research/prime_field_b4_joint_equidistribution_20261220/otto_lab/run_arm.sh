#!/bin/sh
set -eu
DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
exec "$DIR/../native/target/release/b4_joint_equidist" --otto-arm "$1"
