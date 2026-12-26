# Store push card: the 32 raw files of `RAW_FILES.sha256`

**Local development check, not a benchmark record, [pcc:unverified].** This is a command card. **The push was not attempted**: the task forbade it (no store credentials are to be used from this session), `aws` is not installed here (`which aws` printed nothing), and `tools/artifacts/artifacts.py` moves bytes through the `aws` CLI. Everything marked "expected" below is derived from the tool's source and the manifest; none of it was observed from a real push. Only the dry run and the local hash check below were run.

Policy and tool: `docs/artifacts.md`, `tools/artifacts/artifacts.py` (config `.artifacts/config.json`, remote `s3://setec-astronomy-artifacts/store`). Why these files: they are data-suffixed (`.jsonl .log .bin.gz`) and over the 64 KiB threshold, and the artifact gate fails a PR that commits them (CI run 46216282468, "artifacts" workflow, conclusion `failure`, for the PNG and PDF renders of this directory).

## What was checked on disk (2026-11-29T06:40Z, HEAD `bb3c2220f06a4dd77596d4250fa1693865e4d9e0`)

| check | command | result |
|:--|:--|:--|
| manifest rows | `grep -vc '^#' RAW_FILES.sha256` | 32 |
| files present | `ls`/`[ -f ]` on each path | **32 of 32 present, 0 missing** |
| size matches the manifest | `stat -c %s` against column 2 | 32 of 32 equal (total 32,265,734 bytes = 32.3 MB) |
| hashes match | `sha256sum -c` on the manifest converted below | **32 of 32 `OK`, 0 failed, exit 0** |
| push dry run | `python3 tools/artifacts/artifacts.py push --dry-run <32 files>` | exit 0, prints the 32 files, `32 files, 32.3 MB (dry run)`; `git status --short` identical before and after; no `.artifacts.json` created |

`RAW_FILES.sha256` is tab-separated `path<TAB>bytes<TAB>sha256` with `#` comments, which `sha256sum -c` cannot read directly. Convert it, from `research/rsa_classical_leads_20261129`:

```sh
cd /home/user/cryptanalysis/research/rsa_classical_leads_20261129
grep -v '^#' RAW_FILES.sha256 | awk -F'\t' '{print $3"  "$1}' > /tmp/raw.sha256sum   # "<sha256>  <path>"
sha256sum -c /tmp/raw.sha256sum          # expect 32 lines ending ": OK", exit 0
```

Not in the manifest, and not mine to move: other lanes of this workflow have since written more files over 64 KiB under this directory (`coprsa/item3/coprsa_dim41.bin` 2,405,528 B, `coprsa/item3/coprsa_panel.bin` 2,592,232 B, five `coprsa/item3/work/*.txt` of 1.05 to 2.56 MB, `coprsa/item5/seeds_v2.json` 454,785 B, `coprsa/seeds.json` 295,664 B, `rsaorc/results.json` 254,215 B, `rsaorc/repair/results.json` 220,139 B). The two `.bin` files and the `.txt` files over 1 MiB would trip the same gate; the `.json` files may or may not (the policy lists `.json.xz`, not `.json`). Run `python3 tools/artifacts/artifacts.py check origin/main HEAD` on the final commit and extend `RAW_FILES.sha256` before pushing if it flags them.

## Push commands

Preconditions: run from the repository root `/home/user/cryptanalysis`; the aws CLI installed and authorised for the bucket by the executor's existing AWS identity; no unresolved merge conflicts (the tool refuses otherwise). Pass **explicit files**, not the directory: the files are untracked and gitignored, and for a directory argument the tool only considers tracked files and would report "no such file or directory". An explicit file moves regardless of policy.

```sh
cd /home/user/cryptanalysis
R=research/rsa_classical_leads_20261129

# 1. the exact 32 paths, taken from the manifest
grep -v '^#' $R/RAW_FILES.sha256 | cut -f1 | sed "s#^#$R/#" > /tmp/push_paths.txt
wc -l < /tmp/push_paths.txt                      # expect 32

# 2. re-check hashes immediately before upload (expect 32 OK)
( cd $R && grep -v '^#' RAW_FILES.sha256 | awk -F'\t' '{print $3"  "$1}' | sha256sum -c - | grep -vc ': OK$' )   # expect 0

# 3. dry run (read-only; same listing as the one run today)
xargs -a /tmp/push_paths.txt python3 tools/artifacts/artifacts.py push --dry-run
#    expect last line: "32 files, 32.3 MB (dry run)"

# 4. the push (uploads to s3://setec-astronomy-artifacts/store/sha256/<aa>/<hex>, write-once)
xargs -a /tmp/push_paths.txt python3 tools/artifacts/artifacts.py push --jobs 4
#    expect on stderr: "  32/32 stored" then
#    "moved 32 files (32.3 MB; N uploaded, M already stored) into 3 manifests; review with `git status` and commit"
```

Note the failure mode in the tool's own source: if the bucket returns "S3 has disabled access to this resource", the message says the bucket owner must restore access or the remote must be replaced (`ARTIFACTS_REMOTE`); IAM changes and retries cannot repair it. In that case stop and report; do not point the remote elsewhere without the owner.

## Expected `.artifacts.json` outcome

`push` writes one manifest per **file directory** (schema `artifacts.manifest/v1`, one sorted entry per line, `{"sha256", "bytes"}` only), writes a managed `.gitignore` block next to each, runs `git rm --cached --ignore-unmatch` on the files (a no-op: they were never tracked) and `git add -f` on the manifests and `.gitignore` files. The main session commits those six files; the bytes are not committed. The hand-written `.gitignore` in this directory (store-policy raw files) becomes redundant and may be removed in the same commit.

| manifest | entries | byte total |
|:--|--:|--:|
| `research/rsa_classical_leads_20261129/coprsa/.artifacts.json` | 5 (`results.jsonl`, `results_addendum.jsonl`, `results_v1_compress_first_version.jsonl`, `run.log`, `run_v1.log`) | 3,439,475 |
| `research/rsa_classical_leads_20261129/rsaorc/raw/.artifacts.json` | 13 (`correct_n1_rep0..2`, `correct_n2_rep10`, `leaky_n1_rep0`, `planted{1000,100,10,3,1}_n1_rep0`, `planted{10,1,3}_n2_rep10`; all `.bin.gz`) | 16,126,764 |
| `research/rsa_classical_leads_20261129/rsaorc/repair/raw/.artifacts.json` | 14 (`planted0_n1_rep0..2`, `planted0_n2_rep10`, `planted{1000,100,10,3}_n1_rep0`, `planted1_n1_rep0..2`, `planted{10,1,3}_n2_rep10`; all `.bin.gz`) | 12,699,495 |

(The 5 + 13 + 14 split and the three directories were computed from the manifest and the tool's `write_manifest`; the byte totals are the sums of column 2. Each entry is exactly the manifest row: same name, same sha256, same bytes.)

Check the written manifests against `RAW_FILES.sha256` (tested here against manifests generated by the tool's own `write_manifest` into a scratch tree: 3 `OK`, exit 0; with one byte count altered: 1 `DIFF`, exit 1):

```sh
cat > /tmp/cmp_manifests.py <<'PY'
import json, pathlib, sys, collections
root = pathlib.Path(sys.argv[1]); lane = pathlib.PurePosixPath(sys.argv[2])
want = collections.defaultdict(dict)
for l in (root / lane / "RAW_FILES.sha256").read_text().splitlines():
    if not l or l.startswith("#"): continue
    p, b, h = l.split("\t")
    pp = pathlib.PurePosixPath(p)
    want[str(pp.parent)][pp.name] = {"sha256": h, "bytes": int(b)}
bad = 0
for d, files in sorted(want.items()):
    m = root / lane / d / ".artifacts.json"
    got = json.loads(m.read_text()) if m.exists() else {}
    ok = got.get("schema") == "artifacts.manifest/v1" and got.get("files") == files
    print(("OK   " if ok else "DIFF ") + str(lane / d / ".artifacts.json"), len(files), "entries")
    bad += not ok
sys.exit(1 if bad else 0)
PY
python3 /tmp/cmp_manifests.py /home/user/cryptanalysis research/rsa_classical_leads_20261129   # expect 3 OK, exit 0
```

## Verification: re-hash the pulled files against `RAW_FILES.sha256`

Two traps. `pull --source auto` reads Git history for an `s3://` remote and these files were never committed, so use `--source remote`. `push` also inserts every file into the local cache (`~/.cache/crypto-store`), and a pull served from that cache proves nothing about S3, so point `ARTIFACTS_CACHE` at an empty directory. Move the originals aside first so the pull has something to hydrate.

```sh
cd /home/user/cryptanalysis
R=research/rsa_classical_leads_20261129
BK=/tmp/raw_backup_$(date -u +%Y%m%dT%H%M%SZ); mkdir -p "$BK"

# 1. move the 32 originals aside (repo-relative paths from /tmp/push_paths.txt, structure preserved)
while read -r f; do mkdir -p "$BK/$(dirname "$f")"; mv "$f" "$BK/$f"; done < /tmp/push_paths.txt

# 2. pull from the store with an empty cache
export ARTIFACTS_CACHE=$(mktemp -d)
python3 tools/artifacts/artifacts.py pull --source remote $R/coprsa $R/rsaorc/raw $R/rsaorc/repair/raw
#    expect: "hydrated 32 files (32.3 MB); 0 already present"

# 3. the tool's own check, remote head-object included (expect "32 entries: 32 hydrated, 0 not pulled, 0 problems")
python3 tools/artifacts/artifacts.py verify --remote $R/coprsa $R/rsaorc/raw $R/rsaorc/repair/raw

# 4. independent re-hash of the pulled bytes against the committed manifest (expect 32 ": OK", exit 0)
( cd $R && grep -v '^#' RAW_FILES.sha256 | awk -F'\t' '{print $3"  "$1}' | sha256sum -c - )

# 5. pulled bytes equal the originals (expect no output)
while read -r f; do cmp -s "$f" "$BK/$f" || echo "DIFFERS $f"; done < /tmp/push_paths.txt

# 6. on any failure, restore:  while read -r f; do mv -f "$BK/$f" "$f"; done < /tmp/push_paths.txt
```

Pass criterion: steps 2 to 5 print the expected lines, with 32 of 32 `OK`, 0 problems and no `DIFFERS`. A file that hashes differently is a failed store round trip, not a result; keep the backup and report it.

Caveat: `verify` and `pull` only see manifests that are tracked or staged. `push` stages them with `git add -f`; if they are not staged (for example in a fresh checkout before the commit), these commands report 0 entries. Stage or commit the manifests first.
