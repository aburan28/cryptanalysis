#!/usr/bin/env bash
# Reproduce the computational portions of THEOREM.md.
set -euo pipefail
cd "$(dirname "$0")"

gap_command=${GAP_COMMAND:-gap}
python3 -c 'import sympy; assert sympy.__version__ == "1.14.0", sympy.__version__'
replay_directory=$(mktemp -d)
trap 'rm -rf "$replay_directory"' EXIT

cat > "$replay_directory/versions.g" <<'EOF'
if GAPInfo.Version<>"4.14.0" then Error("GAP version mismatch"); fi;
if PackageInfo("smallgrp")[1].Version<>"1.5.4" then Error("SmallGrp version mismatch"); fi;
Print("versions checked\n");
QUIT;
EOF
"$gap_command" -q -b -T "$replay_directory/versions.g" > "$replay_directory/versions.txt" 2>&1
if test "$(cat "$replay_directory/versions.txt")" != 'versions checked'; then
    cat "$replay_directory/versions.txt" >&2
    echo 'Dependency probe failed. GAP_COMMAND should forward flags unchanged.' >&2
    exit 1
fi

python3 construction-audit.py
python3 positive-audit.py
bash check-ambiguity.sh

for replay in tame seven-wild positive; do
    "$gap_command" -q -b -T "$replay.g" > "$replay_directory/$replay.txt" 2>&1
    if rg -n 'Error|Syntax warning|Syntax error' "$replay_directory/$replay.txt"; then
        exit 1
    fi
    if test "$replay" = tame; then
        test "$(tail -n 1 "$replay_directory/$replay.txt")" = 'audit complete'
    else
        test "$(tail -n 1 "$replay_directory/$replay.txt")" = 'check complete'
    fi
    if test -f "$replay-output.txt"; then
        diff -u "$replay-output.txt" "$replay_directory/$replay.txt"
    fi
    cat "$replay_directory/$replay.txt"
done
echo 'Computational replay complete. Written geometry still requires review.'
