#!/usr/bin/env bash
set -euo pipefail
BIN="../native/target/release/kummob"
"$BIN" otto-eval --arm "$OTTO_ARM" --seed "$OTTO_SEED" > "$OTTO_METRICS"
