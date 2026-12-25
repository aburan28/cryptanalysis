#!/usr/bin/env bash
# End-to-end checkpoint tests with directory-backed gsutil and AWS executables.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
checkpoint=$here/../checkpoint.sh
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
fail() { echo "FAIL: $*" >&2; exit 1; }

mkdir -p "$T/bin" "$T/home"
ln -s "$here/fake-gsutil.sh" "$T/bin/gsutil"
cat > "$T/bin/aws" <<'AWS'
#!/usr/bin/env bash
set -euo pipefail
while [ $# -gt 0 ]; do
  case "$1" in
    --region|--profile) shift 2 ;;
    *) break ;;
  esac
done
exec "$(dirname "$0")/fake-aws" "$@"
AWS
ln -s "$here/fake-aws.sh" "$T/bin/fake-aws"
chmod +x "$T/bin/aws" "$here/fake-gsutil.sh" "$here/fake-aws.sh"
export PATH="$T/bin:/usr/bin:/bin" HOME="$T/home"
export FAKE_GCS_ROOT="$T/gcs" FAKE_S3_ROOT="$T/s3" FAKE_GSUTIL_LOG="$T/gsutil.log"
export CHECKPOINT_TRANSPORT=gcs CHECKPOINT_GCS_BUCKET=fixture-bucket
export CHECKPOINT_TOKEN_FILE="$T/no-token" CHECKPOINT_UPLOAD_TOKEN=

git init -q -b main "$T/repo"
cd "$T/repo"
git config user.name 'Checkpoint GCS test'
git config user.email 'checkpoint-gcs@example.invalid'
printf '.resume/\n' > .gitignore
printf 'tracked\n' > tracked.txt
git add .gitignore tracked.txt
git commit -qm 'Fixture repository'
git init -q --bare "$T/fixture.git"
git remote add origin "$T/fixture.git"
git push -q origin main
mkdir -p .resume
cat > .resume/RESUME.md <<'RESUME'
# Resume fixture

## Goal
Exercise the GCS checkpoint transport.

## Lead / hypothesis
Byte readback detects incomplete or corrupt uploads.

## Spec
This temporary repository is the frozen fixture.

## State
No checkpoint has been pushed yet.

## Next steps
Run the transport test.

## Runs in flight
None.

## Stop and success conditions
All upload, failure, pointer, URI and restore checks pass.
RESUME

"$checkpoint" status > "$T/status-initial"
grep -q '^gcs target : gs://fixture-bucket/checkpoints/fixture/main/$' "$T/status-initial"
"$checkpoint" gate > "$T/gate-output"
grep -q '^checkpoint: gs://fixture-bucket/checkpoints/fixture/main/' "$T/gate-output"
read -r _ stamp uri < .resume/.last-push
[[ "$uri" == gs://fixture-bucket/checkpoints/fixture/main/"$stamp"/ ]] || fail "GCS URI custody"
remote="$FAKE_GCS_ROOT/fixture-bucket/checkpoints/fixture/main"
[ "$(cat "$remote/LATEST")" = "$stamp" ] || fail "LATEST points at $stamp"
for object in checkpoint.tar.gz RESUME.md meta.json; do
  [ -f "$remote/$stamp/$object" ] || fail "missing uploaded $object"
  [ "$(grep -F -c "gs://fixture-bucket/checkpoints/fixture/main/$stamp/$object" "$FAKE_GSUTIL_LOG")" = 2 ] \
    || fail "$object was not uploaded and read back"
done
[ "$(grep -F -c 'gs://fixture-bucket/checkpoints/fixture/main/LATEST' "$FAKE_GSUTIL_LOG")" = 2 ] \
  || fail "LATEST was not uploaded and read back"
cmp .resume/RESUME.md "$remote/$stamp/RESUME.md"
grep -F -q "\"transport\": \"gcs\"" "$remote/$stamp/meta.json"
grep -F -q "\"uri\": \"$uri\"" "$remote/$stamp/meta.json"
grep -F -q 'CHECKPOINT_TRANSPORT=gcs scripts/checkpoint.sh restore fixture/main/' "$remote/$stamp/meta.json"
"$checkpoint" status > "$T/status-current"
grep -q 'last push : current' "$T/status-current"
grep -q "gs://fixture-bucket/checkpoints/fixture/main/$stamp/" "$T/status-current"
"$checkpoint" list fixture > "$T/list-output"
grep -q "^$stamp  fixture/main$" "$T/list-output"
shared=$("$checkpoint" share fixture/main)
[ "$shared" = "${uri}checkpoint.tar.gz" ] || fail "share returned $shared"
CHECKPOINT_TRANSPORT=auto "$checkpoint" restore "$shared" "$T/restored" > "$T/restore-output"
cmp .resume/RESUME.md "$T/restored/.resume/RESUME.md"
grep -F -q "\"uri\": \"$uri\"" "$T/restored/.resume/restored-from.json"
printf 'PASS: upload/readback/gate, LATEST, URI custody, list/share/restore\n'

cp .resume/.last-push "$T/last-push-good"
cp "$remote/LATEST" "$T/latest-good"
printf 'blocked change\n' >> tracked.txt
sleep 1
if FAKE_GCS_FAIL_UPLOAD_MATCH=/checkpoint.tar.gz "$checkpoint" gate > "$T/failed-gate.log" 2>&1; then
  fail "gate accepted a failed archive upload"
fi
cmp "$T/last-push-good" .resume/.last-push
cmp "$T/latest-good" "$remote/LATEST"
sleep 1
if FAKE_GCS_FAIL_UPLOAD_MATCH=/meta.json "$checkpoint" gate > "$T/failed-sidecar-gate.log" 2>&1; then
  fail "gate accepted a failed meta.json upload"
fi
cmp "$T/last-push-good" .resume/.last-push
cmp "$T/latest-good" "$remote/LATEST"
git checkout -q -- tracked.txt
sleep 1
if FAKE_GCS_CORRUPT_READ_MATCH=/meta.json "$checkpoint" push --force > "$T/failed-readback.log" 2>&1; then
  fail "push accepted corrupt meta.json readback"
fi
cmp "$T/last-push-good" .resume/.last-push
cmp "$T/latest-good" "$remote/LATEST"
sleep 1
if FAKE_GCS_FAIL_READ_MATCH=/LATEST "$checkpoint" push --force > "$T/failed-latest.log" 2>&1; then
  fail "push accepted failed LATEST readback"
fi
cmp "$T/last-push-good" .resume/.last-push
new_latest=$(cat "$remote/LATEST")
[ -f "$remote/$new_latest/checkpoint.tar.gz" ] || fail "new LATEST names an incomplete checkpoint"
[ -f "$remote/$new_latest/RESUME.md" ] || fail "new LATEST lacks RESUME.md"
[ -f "$remote/$new_latest/meta.json" ] || fail "new LATEST lacks meta.json"
printf 'PASS: failed upload/readback preserve local state and pointer completeness\n'

rm "$remote/$stamp/checkpoint.tar.gz"
if "$checkpoint" restore "$shared" "$T/missing-archive" > "$T/missing-archive.log" 2>&1; then
  fail "restore accepted a missing archive"
fi
[ ! -e "$T/missing-archive" ] || fail "missing archive left a restored worktree"
rm "$remote/LATEST"
if "$checkpoint" restore fixture/main "$T/missing-latest" > "$T/missing-latest.log" 2>&1; then
  fail "restore accepted missing LATEST"
fi
[ ! -e "$T/missing-latest" ] || fail "missing LATEST left a restored worktree"
if "$checkpoint" list absent > "$T/missing-list.log" 2>&1; then
  fail "list accepted a missing repository prefix"
fi
printf 'PASS: missing objects fail without creating restore state\n'

export AWS_ACCESS_KEY_ID=test AWS_SECRET_ACCESS_KEY=test
CHECKPOINT_TRANSPORT=auto CHECKPOINT_BUCKET=fixture-s3 CHECKPOINT_GCS_BUCKET=must-not-be-used \
  FAKE_GSUTIL_DENY=1 "$checkpoint" push > "$T/s3-auto-output"
read -r _ s3_stamp s3_uri < .resume/.last-push
[[ "$s3_uri" == s3://fixture-s3/checkpoints/fixture/main/"$s3_stamp"/ ]] || fail "auto selected GCS"
s3_remote="$FAKE_S3_ROOT/fixture-s3/checkpoints/fixture/main"
[ "$(cat "$s3_remote/LATEST")" = "$s3_stamp" ] || fail "S3 LATEST regression"
tar -xOf "$s3_remote/$s3_stamp/checkpoint.tar.gz" ./meta.json > "$T/s3-meta.json"
grep -F -q '"transport": "s3"' "$T/s3-meta.json"
grep -F -q "\"s3\": \"$s3_uri\"" "$T/s3-meta.json"
CHECKPOINT_TRANSPORT=auto CHECKPOINT_BUCKET=fixture-s3 CHECKPOINT_GCS_BUCKET=must-not-be-used \
  FAKE_GSUTIL_DENY=1 "$checkpoint" status > "$T/s3-status"
grep -q '^s3 target : s3://fixture-s3/checkpoints/fixture/main/$' "$T/s3-status"
CHECKPOINT_TRANSPORT=s3 CHECKPOINT_BUCKET=fixture-s3 FAKE_GSUTIL_DENY=1 "$checkpoint" status > "$T/s3-explicit-status"
grep -q '^s3 target :' "$T/s3-explicit-status"
env -u CHECKPOINT_GCS_BUCKET CHECKPOINT_TRANSPORT=gcs "$checkpoint" status > "$T/gcs-default-status"
grep -q '^gcs target : gs://clyde-frog/' "$T/gcs-default-status"
if CHECKPOINT_TRANSPORT=invalid "$checkpoint" status > "$T/invalid.log" 2>&1; then
  fail "invalid transport was accepted"
fi
if "$checkpoint" presign-upload > "$T/gcs-presign.log" 2>&1; then
  fail "GCS presign-upload was accepted"
fi
printf 'PASS: auto and explicit s3 never call gsutil; GCS bucket default is opt-in\n'
printf 'checkpoint-gcs: all checks passed\n'
