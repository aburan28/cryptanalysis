#!/usr/bin/env bash
set -euo pipefail
/home/adamburan/.gemini/antigravity-cli/brain/448876c0-6d3a-4375-b799-9d43db1ba517/scratch/bestofk_highpower otto "$1" "$2" "$3" "$4" "$5" | python3 -c 'import json,sys; d=json.load(sys.stdin); json.dump({k:v for k,v in d.items() if isinstance(v,int)}, open(sys.argv[1],"w"))' "$OTTO_METRICS"
