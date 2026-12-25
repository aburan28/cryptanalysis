#!/usr/bin/env bash
# Directory-backed gsutil substitute for checkpoint transport tests.
set -euo pipefail

[ "${FAKE_GSUTIL_DENY:-0}" = 0 ] || { echo "fake gsutil: unexpected call" >&2; exit 97; }
[ -n "${FAKE_GCS_ROOT:-}" ] || { echo "fake gsutil: FAKE_GCS_ROOT is unset" >&2; exit 2; }
[ "${1:-}" = -q ] && shift
cmd="${1:-}"; shift || true

loc() {
  case "$1" in gs://*) printf '%s/%s\n' "$FAKE_GCS_ROOT" "${1#gs://}" ;; *) printf '%s\n' "$1" ;; esac
}

case "$cmd" in
  cp)
    [ "${1:-}" = -q ] && shift
    src="${1:-}"; dst="${2:-}"
    [ -n "$src" ] && [ -n "$dst" ] || exit 2
    [ -z "${FAKE_GSUTIL_LOG:-}" ] || printf 'cp\t%s\t%s\n' "$src" "$dst" >> "$FAKE_GSUTIL_LOG"
    if [[ "$src" == gs://* ]]; then
      [ -z "${FAKE_GCS_FAIL_READ_MATCH:-}" ] || [[ "$src" != *"$FAKE_GCS_FAIL_READ_MATCH"* ]] || exit 1
      from="$(loc "$src")"
      [ -f "$from" ] || { echo "fake gsutil: missing $src" >&2; exit 1; }
      if [ "$dst" = - ]; then
        cat "$from"
        [ -z "${FAKE_GCS_CORRUPT_READ_MATCH:-}" ] || [[ "$src" != *"$FAKE_GCS_CORRUPT_READ_MATCH"* ]] || printf 'corrupt\n'
      else
        mkdir -p "$(dirname "$dst")"
        cp "$from" "$dst"
        [ -z "${FAKE_GCS_CORRUPT_READ_MATCH:-}" ] || [[ "$src" != *"$FAKE_GCS_CORRUPT_READ_MATCH"* ]] || printf 'corrupt\n' >> "$dst"
      fi
    else
      [ -z "${FAKE_GCS_FAIL_UPLOAD_MATCH:-}" ] || [[ "$dst" != *"$FAKE_GCS_FAIL_UPLOAD_MATCH"* ]] || exit 1
      [[ "$dst" == gs://* ]] || exit 2
      to="$(loc "$dst")"
      mkdir -p "$(dirname "$to")"
      cp "$src" "$to"
    fi
    ;;
  ls)
    [ "${1:-}" = -r ] && shift
    uri="${1:-}"
    [[ "$uri" == gs://* ]] || exit 2
    root="$(loc "$uri")"
    [ -d "$root" ] || { echo "fake gsutil: missing $uri" >&2; exit 1; }
    find "$root" -type f -print | LC_ALL=C sort | while IFS= read -r file; do
      rel="${file#"$FAKE_GCS_ROOT"/}"
      printf 'gs://%s\n' "$rel"
    done
    ;;
  *) echo "fake gsutil: unsupported command $cmd" >&2; exit 2 ;;
esac
