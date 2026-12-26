#!/usr/bin/env bash
# Fetch finished results from pods listed in runpod_pods.txt (or given as "<plan> <id>" args) into <dest>/<plan>/.
#   scale/runpod_fetch.sh <dest> [--delete]
set -uo pipefail
DEST=${1:?dest}; DELETE=${2:-}
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$DEST"
while read -r ts plan id image commit; do
  [ -z "${id:-}" ] && continue
  url="https://$id-8000.proxy.runpod.net"
  if curl -fsS -m 20 "$url/DONE" >/dev/null 2>&1; then
    mkdir -p "$DEST/$plan"
    curl -fsS -m 600 "$url/results.tar.gz" -o "$DEST/$plan/results.tar.gz" && curl -fsS -m 20 "$url/results.sha256" -o "$DEST/$plan/results.sha256" \
      && (cd "$DEST/$plan" && sha256sum -c results.sha256 >/dev/null && tar xzf results.tar.gz && echo "$plan: fetched and verified ($(du -sh ds | cut -f1))") \
      && echo "$ts $plan $id $image $commit" >> "$DEST/fetched.txt" \
      && { [ "$DELETE" = "--delete" ] && runpodctl pod delete "$id" >/dev/null && echo "$plan: pod $id deleted"; }
  else
    status=$(curl -fsS -m 20 "$url/cell.log" 2>/dev/null | tail -1)
    echo "$plan ($id): not done; last log line: ${status:-<no http yet>}"
  fi
done < <(grep -v -F -f <(cut -d' ' -f3 "$DEST/fetched.txt" 2>/dev/null || true) "$HERE/runpod_pods.txt" 2>/dev/null || cat "$HERE/runpod_pods.txt")
