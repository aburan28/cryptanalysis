#!/usr/bin/env python3
"""Custody checks for the L1 lead-sweep run trees (owner review of
cryptanalysis #2254, 2026-12-03).  analyze.py and compare_a2.py read rows only
through this module; anything it cannot authenticate raises CustodyError and
the caller writes no ratio, verdict comparison or reach figure.

Run level (open_run):
- manifest schema, lead id and phase; spec sha256 equal to the pinned value
  and to the spec file on disk; registry sha256 and pilot binary sha256 equal
  to the pinned values; the cryptanalysis checkout clean;
- every cell command at the pinned field p; the two arms of a cell identical
  apart from the presentation flags and the output path;
- cell files read from the committed archive cells.tar.xz when it exists
  (its sha256 recorded); an unarchived cells/ directory is accepted only for a
  run without an archive and is labelled so; when both exist they must agree
  byte for byte.

Row level (load_arm):
- required fields on every tower row, and the metrics on every completed row;
- p equal to the pinned field, m equal to the cell's m, presentation equal to
  the arm's expected presentation;
- no duplicate (control, m, kind, t, target, target_index) key in an arm;
- an input digest per row: sha256 over (p, m, kind, t, target, target_index,
  curve, tower, x_r), the public input of the system.  Any join of two rows
  (lead against raw, run against run) must have equal digests.

Accounting (load_arm): every planned tower row of the cell's command (kinds x
t ladder x targets) is classified as completed, failed (finished with
planted_ok false), timed_out (row budget), not_attempted (the pilot's own
stop rules, read from the cell log: every run at a t timed out, or |V| > p/16),
or censored (the cell process was killed or timed out before reaching it).  A
planned row missing for any other reason raises CustodyError.  The cell's
terminal status (status.json) must exist for every cell that has output, and
status "ok" must coincide with the pilot's closing summary line, whose row
count must match the rows read.
"""
import hashlib
import io
import json
import re
import tarfile
from pathlib import Path

P = 786433
PINNED = {
    "p": P,
    "registry_sha256": "e840213ad5cfcc8c9d676204ee68ff3b9050f34bc91f73940a8327131d38bee2",
    "pilot_sha256": "755926f1943b8c8638c5221a380e61517ca13f4ba81c63f2e00a958cd1cbf378",
    "spec": {
        "LEAD-pkm-rr-presentation-20261202":
            ("lead-rr-presentation.json", "82add8637bd79c4c2bca052b877c22ee41d0d566241d65b3a7da329d27accb81", "rr"),
        "LEAD-pkm-rrsub-presentation-20261202":
            ("lead-rrsub-presentation.json", "7230977e30add96cc01e09539945836cd76511c48c195c691da1f76bf28b931d", "rrsub"),
        "LEAD-pkm-sym-reference-20261202":
            ("lead-sym-reference.json", "fd9c06d4648d1cb011937040492bb6d4077643fbbdb1f43623eb3cecd4f3f41d", "sym"),
    },
}
REQUIRED_ROW = ("m", "kind", "t", "target", "target_index", "p", "curve", "tower", "x_r", "timed_out",
                "presentation", "wall_s", "control")
REQUIRED_DONE = ("max_cols", "n_vars", "solving_degree_max")
INPUT_FIELDS = ("p", "m", "kind", "t", "target", "target_index", "curve", "tower", "x_r")
REPLAY_FIELDS = ("max_cols", "n_vars", "solving_degree_max", "x_r", "planted_ok")
STOP_RE = re.compile(r"^-- (\w+) m=(\d+) (\w+): (?:every run at t = (\d+) timed out|\|V\| = \d+ > p/16 at t = (\d+)); stopping")
PRESENTATION_FLAGS = ("--tower-presentation",)


class CustodyError(Exception):
    pass


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def input_digest(r):
    return sha256_bytes(json.dumps({k: r[k] for k in INPUT_FIELDS}, sort_keys=True,
                                   separators=(",", ":")).encode())


def row_key(r):
    return (r["m"], r["kind"], r["t"], r["target"], r["target_index"])


def opt(cmd, flag, default=None):
    return cmd[cmd.index(flag) + 1] if flag in cmd else default


def normalized_cmd(cmd):
    """The command with machine paths removed: binary by basename, --out by basename."""
    out = list(cmd)
    out[0] = Path(out[0]).name
    if "--out" in out:
        i = out.index("--out")
        out[i + 1] = Path(out[i + 1]).name
    return out


def arm_config(cmd):
    """The parts of a cell command both arms must share (no controls, presentation or output)."""
    c = normalized_cmd(cmd)
    drop = {"--controls", "--out"} | set(PRESENTATION_FLAGS)
    out, i = [], 1
    while i < len(c):
        if c[i] in drop:
            i += 2
            continue
        out.append(c[i])
        i += 1
    return out


class Run:
    def __init__(self, path, manifest, files, source, archive_sha256, presentation):
        self.path = Path(path)
        self.manifest = manifest
        self.files = files            # "pkm-m2/baseline.jsonl" -> bytes
        self.source = source          # "cells.tar.xz" or "cells/ (unarchived)"
        self.archive_sha256 = archive_sha256
        self.presentation = presentation
        self.jobs = int(manifest.get("jobs") or 1)
        self.verdict = None
        v = self.path / "verdict.json"
        if v.exists():
            self.verdict = json.loads(v.read_bytes())

    def identity(self):
        m = self.manifest
        return {"run": self.path.name, "lead_id": m["lead_id"], "jobs": self.jobs, "started": m.get("started"),
                "lead_sha256": m["lead_sha256"], "registry_sha256": m["registry_sha256"],
                "pilot_sha256": m["binaries"]["pilot"]["sha256"],
                "cryptanalysis_commit": m["cryptanalysis"]["commit"],
                "memory_ceiling_gib": m.get("memory_ceiling_gib"),
                "cell_memory_ceiling_gib": m.get("cell_memory_ceiling_gib"),
                "cells_source": self.source, "cells_archive_sha256": self.archive_sha256,
                "verdict": (self.verdict or {}).get("verdict")}


def _read_cells(run_dir):
    run_dir = Path(run_dir)
    arc, cdir = run_dir / "cells.tar.xz", run_dir / "cells"
    files = {}
    if arc.exists():
        data = arc.read_bytes()
        with tarfile.open(fileobj=io.BytesIO(data), mode="r:xz") as tf:
            for mem in tf.getmembers():
                if not mem.isfile():
                    continue
                name = mem.name
                if not name.startswith("cells/"):
                    raise CustodyError(f"{arc}: unexpected member {name}")
                rel = name[len("cells/"):]
                if rel in files:
                    raise CustodyError(f"{arc}: duplicate member {name}")
                files[rel] = tf.extractfile(mem).read()
        if cdir.exists():
            for f in sorted(cdir.rglob("*")):
                if f.is_file():
                    rel = str(f.relative_to(cdir))
                    if rel not in files or files[rel] != f.read_bytes():
                        raise CustodyError(f"{run_dir}: cells/{rel} differs from cells.tar.xz")
            if any(not (cdir / rel).exists() for rel in files):
                raise CustodyError(f"{run_dir}: cells.tar.xz has files missing from cells/")
        return files, "cells.tar.xz", sha256_bytes(data)
    if cdir.exists():
        for f in sorted(cdir.rglob("*")):
            if f.is_file():
                files[str(f.relative_to(cdir))] = f.read_bytes()
        return files, "cells/ (unarchived)", None
    raise CustodyError(f"{run_dir}: no cells.tar.xz and no cells/")


def open_run(run_dir, spec_dir, pinned=PINNED):
    run_dir = Path(run_dir)
    m = json.loads((run_dir / "manifest.json").read_bytes())
    if m.get("schema") != "lead-testing.run/v1":
        raise CustodyError(f"{run_dir}: manifest schema {m.get('schema')}")
    lead = m.get("lead_id")
    if lead not in pinned["spec"] or run_dir.parent.name != lead:
        raise CustodyError(f"{run_dir}: lead id {lead} not pinned or not this directory's")
    spec_name, spec_sha, presentation = pinned["spec"][lead]
    disk = sha256_bytes((Path(spec_dir) / spec_name).read_bytes())
    if m.get("lead_sha256") != spec_sha or disk != spec_sha:
        raise CustodyError(f"{run_dir}: spec sha256 manifest {m.get('lead_sha256')} disk {disk} pinned {spec_sha}")
    if m.get("registry_sha256") != pinned["registry_sha256"]:
        raise CustodyError(f"{run_dir}: registry sha256 {m.get('registry_sha256')}")
    if m.get("binaries", {}).get("pilot", {}).get("sha256") != pinned["pilot_sha256"]:
        raise CustodyError(f"{run_dir}: pilot sha256 {m.get('binaries')}")
    if m.get("cryptanalysis", {}).get("dirty") is not False:
        raise CustodyError(f"{run_dir}: instrument checkout dirty or unrecorded")
    for cell in m.get("cells", []):
        if not cell.get("arms"):
            if not cell.get("status_hint"):
                raise CustodyError(f"{run_dir}: cell {cell['id']} has no arms and no status hint")
            continue
        cmds = {a["arm"]: a["cmd"] for a in cell["arms"]}
        if set(cmds) != {"baseline", "lead"}:
            raise CustodyError(f"{run_dir}: cell {cell['id']} arms {sorted(cmds)}")
        for arm, cmd in cmds.items():
            if int(opt(cmd, "--p", -1)) != pinned["p"] or int(opt(cmd, "--m", -1)) != cell["m"]:
                raise CustodyError(f"{run_dir}: cell {cell['id']} {arm} not at p = {pinned['p']}, m = {cell['m']}")
        if arm_config(cmds["baseline"]) != arm_config(cmds["lead"]):
            raise CustodyError(f"{run_dir}: cell {cell['id']} arms differ beyond presentation and controls")
        if opt(cmds["baseline"], "--tower-presentation") is not None:
            raise CustodyError(f"{run_dir}: cell {cell['id']} baseline has a presentation flag")
    files, source, arc_sha = _read_cells(run_dir)
    return Run(run_dir, m, files, source, arc_sha, presentation)


def _t_range(cmd, m):
    t_min = int(opt(cmd, "--t-min", 1))
    if m >= 3:
        t_min = max(t_min, 2)
    flag, default = {2: ("--max-t", 10), 3: ("--max-t-m3", 5)}.get(m, ("--max-t-m4", 3))
    return t_min, int(opt(cmd, flag, default))


def load_arm(run, arm, p=P):
    """All tower rows of one arm, authenticated, with the planned-row accounting.

    Returns {"rows": {key: row}, "digest": {key: input digest}, "class": {key: class},
             "cells": {cell id: terminal status and counts}}.
    """
    expect_pres = "raw" if arm == "baseline" else run.presentation
    rows, digest, klass, cells = {}, {}, {}, {}
    for cell in run.manifest["cells"]:
        cid, m = cell["id"], cell["m"]
        if not cell.get("arms"):
            cells[cid] = {"status": cell["status_hint"], "why": cell.get("why")}
            continue
        cmd = next(a["cmd"] for a in cell["arms"] if a["arm"] == arm)
        jl, st, lg = (run.files.get(f"{cid}/{arm}.{x}") for x in ("jsonl", "status.json", "log"))
        if jl is None and st is None:
            cells[cid] = {"status": "not_run"}
            continue
        if st is None:
            raise CustodyError(f"{run.path.name} {cid}/{arm}: output without a terminal status")
        status = json.loads(st)
        seen, summary, n_all = set(), None, 0
        for ln, line in enumerate((jl or b"").decode().splitlines(), 1):
            if not line.strip():
                continue
            r = json.loads(line)
            if "summary" in r:
                if summary is not None:
                    raise CustodyError(f"{run.path.name} {cid}/{arm}: two summary lines")
                summary = r["summary"]
                continue
            if summary is not None:
                raise CustodyError(f"{run.path.name} {cid}/{arm}:{ln}: row after the summary line")
            n_all += 1
            miss = [f for f in REQUIRED_ROW if f not in r]
            if miss:
                raise CustodyError(f"{run.path.name} {cid}/{arm}:{ln}: missing {miss}")
            k = (r["control"],) + row_key(r)
            if k in seen:
                raise CustodyError(f"{run.path.name} {cid}/{arm}:{ln}: duplicate row {k}")
            seen.add(k)
            if r["p"] != p or r["m"] != m:
                raise CustodyError(f"{run.path.name} {cid}/{arm}:{ln}: p {r['p']}, m {r['m']} in cell m = {m}")
            if r["control"] != "tower":
                continue
            if r["presentation"] != expect_pres:
                raise CustodyError(f"{run.path.name} {cid}/{arm}:{ln}: presentation {r['presentation']} != {expect_pres}")
            key = row_key(r)
            if key in rows:
                raise CustodyError(f"{run.path.name} {cid}/{arm}: key {key} in two cells")
            if not r["timed_out"]:
                bad = [f for f in REQUIRED_DONE if not isinstance(r.get(f), int) or r[f] <= 0]
                if bad:
                    raise CustodyError(f"{run.path.name} {cid}/{arm}:{ln}: completed row without {bad}")
            rows[key] = r
            digest[key] = input_digest(r)
            klass[key] = ("timed_out" if r["timed_out"] else "failed" if r.get("planted_ok") is False
                          else "completed")
        ok = status.get("status") == "ok"
        if ok != (summary is not None):
            raise CustodyError(f"{run.path.name} {cid}/{arm}: status {status.get('status')} but summary line "
                               f"{'present' if summary else 'absent'}")
        if summary is not None and (summary.get("rows") != n_all or summary.get("p") != p):
            raise CustodyError(f"{run.path.name} {cid}/{arm}: summary rows {summary.get('rows')} != {n_all} read")
        # planned tower rows and why the missing ones are missing
        stops = {}
        for line in (lg or b"").decode(errors="replace").splitlines():
            mt = STOP_RE.match(line.strip())
            if mt and mt.group(3) == "tower" and int(mt.group(2)) == m:
                stops[mt.group(1)] = ("all_timed_out", int(mt.group(4))) if mt.group(4) else ("size", int(mt.group(5)))
        kinds = opt(cmd, "--kinds", "kummer,dickson,isogeny").split(",")
        t_lo, t_hi = _t_range(cmd, m)
        n_pl, n_rd = int(opt(cmd, "--planted", 0)), int(opt(cmd, "--random", 0))
        pl_max = int(opt(cmd, "--planted-max-t", 10 ** 9))
        counts = {"planned": 0, "completed": 0, "failed": 0, "timed_out": 0, "not_attempted": 0, "censored": 0}
        def targets(t):
            # the pilot numbers a cell's targets 0.. with the planted ones first
            n = n_pl if t <= pl_max else 0
            return [("planted", i) for i in range(n)] + [("random", n + i) for i in range(n_rd)]

        for kind in kinds:
            stop = stops.get(kind)
            for t in range(t_lo, t_hi + 1):
                for tg, i in targets(t):
                    key = (m, kind, t, tg, i)
                    counts["planned"] += 1
                    if key in rows:
                        if stop and t > stop[1] - (stop[0] == "size"):
                            raise CustodyError(f"{run.path.name} {cid}/{arm}: row {key} past the pilot's stop")
                        counts[klass[key]] += 1
                        continue
                    if stop and (t > stop[1] or (stop[0] == "size" and t >= stop[1])):
                        klass[key] = "not_attempted"
                    elif not ok:
                        klass[key] = "censored"
                    else:
                        raise CustodyError(f"{run.path.name} {cid}/{arm}: planned row {key} missing, cell ok")
                    counts[klass[key]] += 1
            if stop and stop[0] == "all_timed_out":
                at = [klass.get((m, kind, stop[1]) + tg) for tg in targets(stop[1])]
                if any(c != "timed_out" for c in at):
                    raise CustodyError(f"{run.path.name} {cid}/{arm}: log says every run at t = {stop[1]} "
                                       f"timed out ({kind}), rows say {at}")
        extra = [k for k in rows if k[0] == m and (k[1] not in kinds or not t_lo <= k[2] <= t_hi)]
        if extra:
            raise CustodyError(f"{run.path.name} {cid}/{arm}: rows outside the planned grid {extra[:3]}")
        cells[cid] = {"status": status.get("status"), "killed_by": status.get("killed_by"),
                      "wall_seconds": status.get("wall_seconds"), "peak_rss_gib": status.get("peak_rss_gib"),
                      "memory_ceiling_gib": status.get("memory_ceiling_gib"),
                      "concurrent_jobs": status.get("concurrent_jobs"), "summary_line": summary is not None,
                      **counts}
    return {"rows": rows, "digest": digest, "class": klass, "cells": cells}


def completed(arm_data):
    return {k: r for k, r in arm_data["rows"].items() if arm_data["class"][k] == "completed"}


def join(a, b, what):
    """Keys completed in both arms; the two rows of every pair must share the input digest."""
    keys = sorted(set(completed(a)) & set(completed(b)))
    for k in keys:
        if a["digest"][k] != b["digest"][k]:
            raise CustodyError(f"{what}: input digest differs at {k}")
    return keys


def replay(a, b, what):
    """Rows completed in two raw arms of the same program and seeds: every replay field must agree,
    and every row present in both (completed or not) must share the input digest."""
    for k in sorted(set(a["rows"]) & set(b["rows"])):
        if a["digest"][k] != b["digest"][k]:
            raise CustodyError(f"{what}: input digest differs at {k}")
    keys = join(a, b, what)
    mism = []
    for k in keys:
        for f in REPLAY_FIELDS:
            if a["rows"][k].get(f) != b["rows"][k].get(f):
                mism.append({"key": list(k), "field": f, "a": a["rows"][k].get(f), "b": b["rows"][k].get(f)})
    return {"compared": len(keys), "mismatches": mism}
