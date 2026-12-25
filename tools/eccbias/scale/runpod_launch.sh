#!/usr/bin/env bash
# Launch one Runpod CPU pod per plan in runpod_plans.json, running runpod_cell.sh from a pinned commit.
#   scale/runpod_launch.sh <commit> <n> [plan ...]      (no plan names = all plans)
# Prints "<plan> <pod id>" lines and appends them to runpod_pods.txt. Pods bill until deleted:
# fetch results with runpod_fetch.sh, then `runpodctl pod delete <id>`.
set -euo pipefail
COMMIT=${1:?commit}; N=${2:?n}; shift 2
HERE=$(cd "$(dirname "$0")" && pwd)
RAW="https://raw.githubusercontent.com/isogeny-labs/cryptanalysis/$COMMIT/tools/eccbias/scale/runpod_cell.sh"
PLANS=("$@"); [ ${#PLANS[@]} -eq 0 ] && mapfile -t PLANS < <(python3 -c "import json;print('\n'.join(json.load(open('$HERE/runpod_plans.json'))['plans']))")
for plan in "${PLANS[@]}"; do
  spec=$(python3 - "$HERE/runpod_plans.json" "$plan" "$N" <<'PY'
import json,sys
d=json.load(open(sys.argv[1])); p=d['plans'][sys.argv[2]]; p['n']=int(sys.argv[3]); p['name']=sys.argv[2]
print(json.dumps({'image': p['image'], 'plan': json.dumps({k: v for k, v in p.items() if k not in ('image','apt_note')})}))
PY
)
  image=$(python3 -c "import json,sys;print(json.loads(sys.argv[1])['image'])" "$spec")
  planjson=$(python3 -c "import json,sys;print(json.loads(sys.argv[1])['plan'])" "$spec")
  # the plan travels as an environment variable; the start command fetches the pinned runner and runs it
  pyver=$(python3 -c "import json,sys;print(json.loads(sys.argv[1]).get('python','3.12'))" "$planjson")
  branch=$(git -C "$HERE" rev-parse --abbrev-ref HEAD 2>/dev/null || echo main)
  files=$(git -C "$HERE/../../.." ls-tree -r --name-only "$COMMIT" -- tools/eccbias | sed 's#^tools/eccbias/##' | grep -v '^datasets/' | tr '\n' ' ')
  aptx=$(python3 -c "import json,sys;print(' '.join(json.loads(sys.argv[1]).get('apt_extra',[])))" "$planjson")
  pre=$(python3 -c "import json,sys;print(json.loads(sys.argv[1]).get('pre',''))" "$planjson")
  env=$(python3 -c "import json,sys;print(json.dumps({'ECCBIAS_PLAN': sys.argv[1], 'ECCBIAS_COMMIT': sys.argv[2], 'ECCBIAS_PYTHON': sys.argv[3], 'ECCBIAS_BRANCH': sys.argv[4], 'ECCBIAS_FILES': sys.argv[5], 'ECCBIAS_APT_EXTRA': sys.argv[6], 'ECCBIAS_PRE': sys.argv[7]}))" "$planjson" "$COMMIT" "$pyver" "$branch" "$files" "$aptx" "$pre")
  # pre-step: get curl on the image (EOL Debian releases need the archive mirror first), fetch the pinned runner, run it
  fix='if [ -f /etc/os-release ]; then . /etc/os-release; [ -z "$VERSION_CODENAME" ] && VERSION_CODENAME=$(echo "$VERSION" | sed -n "s/.*(\\([a-z]*\\)).*/\\1/p"); case "$VERSION_CODENAME" in xenial|bionic) sed -i "s/archive.ubuntu.com/old-releases.ubuntu.com/;s/security.ubuntu.com/old-releases.ubuntu.com/" /etc/apt/sources.list;; jessie|stretch|buster|bullseye) s="$VERSION_CODENAME/updates"; [ "$VERSION_CODENAME" = bullseye ] && s=bullseye-security; printf "deb http://archive.debian.org/debian %s main\ndeb http://archive.debian.org/debian-security %s main\n" "$VERSION_CODENAME" "$s" > /etc/apt/sources.list; rm -f /etc/apt/sources.list.d/*; printf "Acquire::Check-Valid-Until \"false\";\nAcquire::AllowInsecureRepositories \"true\";\nAcquire::AllowDowngradeToInsecureRepositories \"true\";\nAPT::Get::AllowUnauthenticated \"true\";\n" > /etc/apt/apt.conf.d/99archive;; esac; fi'
  cmd="sh -c '$fix; cd /tmp && (command -v curl >/dev/null || (apt-get update -qq; apt-get install -y -qq curl ca-certificates || apt-get install -y -qq --force-yes curl ca-certificates) || apk add --no-cache curl ca-certificates bash) && curl -fsSL $RAW -o cell.sh && bash cell.sh \"\$ECCBIAS_COMMIT\" \"\$ECCBIAS_PLAN\"'"
  out=$(runpodctl pod create --compute-type cpu --image "$image" --name "eccbias-$plan" --ports "8000/http" \
        --container-disk-in-gb 15 --env "$env" --docker-args "$cmd" --wait-for running --wait-timeout 8m 2>&1) || true
  id=$(echo "$out" | python3 -c "import json,sys;t=sys.stdin.read();i=t.find('{');print(json.loads(t[i:]).get('id','?')) if i>=0 else print('?')" 2>/dev/null || echo '?')
  echo "$plan $id $image"
  echo "$(date -u +%FT%TZ) $plan $id $image $COMMIT" >> "$HERE/runpod_pods.txt"
done
