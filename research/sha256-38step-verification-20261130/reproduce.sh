#!/usr/bin/env bash
# Reproduce the independent verification of the ePrint 2026/2913 / Zenodo 23066177
# step-reduced SHA-256 collision artifacts. Downloads the open artifact, pins it by
# md5, and runs the from-scratch verifier. No artifact code is executed.
set -euo pipefail
cd "$(dirname "$0")"

URL="https://zenodo.org/records/23066177/files/sha256-step-reduced-collisions-v1.2.tar.gz?download=1"
TARBALL_MD5="7018d98dbe0bea124c7451c2341b06c1"
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT

echo "[1/3] downloading artifact (46 MB) ..."
curl -sSL -o "$WORK/artifact.tar.gz" "$URL"

echo "[2/3] checking md5 ..."
GOT="$(md5sum "$WORK/artifact.tar.gz" | cut -d' ' -f1)"
if [ "$GOT" != "$TARBALL_MD5" ]; then
  echo "md5 MISMATCH: got $GOT expected $TARBALL_MD5" >&2
  exit 1
fi
echo "    md5 OK: $GOT"

tar -xzf "$WORK/artifact.tar.gz" -C "$WORK"
ROOT="$WORK/sha256-step-reduced-collisions-v1.2"

echo "[3/3] running independent verifier ..."
python3 -I verify_indep.py "$ROOT"
