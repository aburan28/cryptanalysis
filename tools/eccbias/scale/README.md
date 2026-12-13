# eccbias at scale

Three tiers (protocol: [docs/SCALE_PROTOCOL.md](../docs/SCALE_PROTOCOL.md)):

1. **Depth tier 1, this host**: `scripts/depth_tier.sh <root> 100000` — 10^5 keys per installed source,
   two replicates, synthetic controls at the same n, gpg at 10^4. About 3.5 CPU-hours.
2. **Breadth tier**: one container per implementation version ([matrix.json](matrix.json)), one job
   per (image, curve, replicate) running `eccbias gen --dist-only`, outputs merged with `eccbias merge`.
3. **Depth tier 3**: 10^6 keys for the anchor sources.

## Running a cell

Inside any image that has the implementation and eccbias installed:

```bash
eccbias gen -g <generator> -c <curve> -n 100000 -o /out --tag run1 \
    --dist-only --jobs $(nproc) --shard-size 5000 --sample 5000 --verify-every 20
```

The output directory for the source holds `dist.*.json`, `meta.json` (records_total = all keys
tallied; the file list is the 5000-key sample), `sample.jsonl.gz`, `provenance.json` and `shards/`.
Shards are atomic and skipped on rerun, so a preempted job is restarted with the same command and
loses at most 5000 keys of work. Ship the directory without `shards/` and `sample.jsonl.gz` when
only distributions are wanted.

## Images

`images/<name>/Dockerfile` (to be added per row of `matrix.json`; none is built yet — this session
has no Docker daemon). Each image: pins the implementation version in its base or source build,
installs `tools/eccbias` from the frozen commit (`pip install /src/tools/eccbias[safe-harness]`,
or `[research-harness]` for python-ecdsa and signed synthetic cells), and has
`eccbias` on `PATH`. Rows whose generator says "to write" need a harness driver first
(`eccbias/harness/`): a small program in the implementation's language that prints one JSON record
per key, like the Go driver (`harness/golang.py`), is the pattern.

## Execution routes

- **isolab-eks** (repository default for CPU experiments): an `isolab.eks.request/v1` custom-command
  job per cell with a digest-pinned image, submitted through the AWS bridge by a caller with the lab's
  AWS identity (`taskq/deploy/eks-karpenter/HARNESS.md` in `crypto`). This session has no AWS identity,
  and the lab's CI shows its stored AWS key is currently refused (`InvalidAccessKeyId`), so the route
  needs the owner's identity or a repaired key. Kubernetes Job template: [job.yaml](job.yaml).
- **GitHub Actions matrix**: free x86 runners, 20 concurrent jobs, no isolation requirement for a
  counting experiment; a workflow with `strategy.matrix` over `matrix.json` rows and curves, each job
  building or pulling its image and uploading the source directory as an artifact. Not written until
  the owner picks the route, because it runs under their GitHub identity.
- **This host**: 4 cores; tier 1 fits, tiers 2-3 do not.

## Merging and analysis

```bash
eccbias merge -o merged/<source> cell1/<source> cell2/<source>   # same source, several hosts
python3 scripts/analyze_lab_dataset.py <root with keys or samples> <package dir>
```

`analyze_lab_dataset.py` treats `run1`/`seed1` as training and `run2`/`seed2` as held-out, as in the
2026-11-29 demonstration.
