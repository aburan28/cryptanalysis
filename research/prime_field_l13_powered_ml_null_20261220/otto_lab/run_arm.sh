#!/bin/sh
set -eu
exec ../native/target/release/l13_powered_ml_null --otto-arm "$1"
