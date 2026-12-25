#!/usr/bin/env python3
"""Frozen public M31 paired screen for power-anchor sparse DAG bases."""
import gzip
import hashlib
import importlib.util
import json
import os
import platform
import random
import resource
import subprocess
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
CRATE = ROOT / "crates/prime-field-auxiliary-ic"
PUBLIC_COMMIT = "d366bbe10d1da3c9b745eeca6f4afd5de9618892"
PUBLIC_PATH = "experiments/prime-field-auxiliary-ic/m31-integrated-local-screen/fresh-public.json"
BSGS_PATH = "experiments/prime-field-auxiliary-ic/m31-knownlog-mitm/bsgs.rs"
ARMS = ("dag384", "power256", "signed320", "bsgs")
ORDER = 2_147_505_293

spec = importlib.util.spec_from_file_location("prior", HERE.parent / "m31-m2-basis-screen/run.py")
prior = importlib.util.module_from_spec(spec)
spec.loader.exec_module(prior)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def frozen(path):
    return subprocess.check_output(["git", "show", f"{PUBLIC_COMMIT}:{path}"], cwd=ROOT)


def seed(target, replicate):
    tag = f"m31-powerdag/v1:{target}:{replicate}".encode()
    return int.from_bytes(hashlib.sha256(tag).digest()[:8], "big")


def child_cpu():
    use = resource.getrusage(resource.RUSAGE_CHILDREN)
    return use.ru_utime + use.ru_stime


def verify_seed_rows(report):
    count = report["seed_relations"]
    assert count == report["columns"] - report["graph_roots"]
    points = [tuple(point) for point in report["base_points"]]
    rows = report["certificate"]["relations"][:count]
    assert len(rows) == count
    for row in rows:
        assert row["a"] == row["b"] == 0 and len(row["terms"]) == 4
        total = None
        for term in row["terms"]:
            point = points[term["column"]]
            assert term["sign"] in (-1, 1)
            if term["sign"] == -1:
                point = (point[0], -point[1] % prior.P)
            total = prior.add(total, point)
        assert total is None
    return count


def main():
    raw = HERE / "RAW.jsonl"
    packed = HERE / "RAW.jsonl.gz"
    assert not raw.exists() and not packed.exists()
    assert not subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT).strip()
    source_commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    public_bytes, bsgs_bytes = frozen(PUBLIC_PATH), frozen(BSGS_PATH)
    public = json.loads(public_bytes)
    targets = [tuple(item["Q"]) for item in public["targets"]]
    assert len(targets) == 5 and tuple(public["G"]) == prior.G
    source_paths = [HERE / "PROTOCOL.md", HERE / "run.py", HERE.parent / "m31-m2-basis-screen/run.py"]
    source_paths += [CRATE / "src" / name for name in
                     ("bin/m31-fast.rs", "field.rs", "pair_index.rs", "solve.rs", "graph.rs")]
    manifest = {
        "schema": "m31-powerdag-manifest/v1", "source_commit": source_commit,
        "public_commit": PUBLIC_COMMIT, "host": platform.platform(),
        "public_sha256": sha(public_bytes), "bsgs_source_sha256": sha(bsgs_bytes),
        "source_sha256": {str(path.relative_to(ROOT)): sha(path.read_bytes()) for path in source_paths},
    }
    with tempfile.TemporaryDirectory(prefix="m31-powerdag-") as directory:
        temp = Path(directory)
        env = os.environ.copy()
        for name in ("M31_FAST_HASH", "M31_PACKED_SIGN", "M31_X_BLOOM", "M31_X_FILTER", "M31_PAIR_BATCH", "M31_TRUSTED_BATCH"):
            env.pop(name, None)
        env["CARGO_TARGET_DIR"] = str(temp / "target")
        subprocess.run(["cargo", "build", "--release", "--offline", "--manifest-path",
                        str(CRATE / "Cargo.toml"), "--bin", "m31-fast", "--lib"],
                       cwd=ROOT, env=env, check=True)
        ic = temp / "target/release/m31-fast"
        rlib = temp / "target/release/libprime_field_auxiliary_ic.rlib"
        bsgs_source = temp / "bsgs.rs"
        bsgs_source.write_bytes(bsgs_bytes)
        bsgs = temp / "bsgs"
        subprocess.run(["rustc", "--edition", "2021", "-O", str(bsgs_source),
                        "--extern", f"prime_field_auxiliary_ic={rlib}", "-o", str(bsgs)],
                       cwd=ROOT, check=True)
        manifest["binary_sha256"] = {"ic": sha(ic.read_bytes()), "bsgs": sha(bsgs.read_bytes())}
        (HERE / "MANIFEST.json").write_text(json.dumps(manifest, indent=2) + "\n")
        blocks = [(target, replicate) for target in range(5) for replicate in range(3)]
        random.Random(312829).shuffle(blocks)
        with raw.open("x") as stream:
            for target, replicate in blocks:
                qx, qy = targets[target]
                rotated = ARMS[(target + replicate) % 4:] + ARMS[:(target + replicate) % 4]
                for arm in rotated:
                    if arm == "bsgs":
                        cmd = [str(bsgs), str(qx), str(qy)]
                    else:
                        base, columns, roots = {
                            "dag384": ("graph4dag", 384, 8),
                            "power256": ("graph4powerdag", 256, 4),
                            "signed320": ("graph4powerdag-signed", 320, 5),
                        }[arm]
                        cmd = [str(ic), "--qx", str(qx), "--qy", str(qy), "--seed", str(seed(target, replicate)),
                               "--columns", str(columns), "--summands", "4", "--base", base,
                               "--graph-roots", str(roots), "--max-ms", "5000", "--max-queries", "100000",
                               "--lanes", "64", "--chunk", "256", "--bitmap-bits", "22"]
                    before = child_cpu()
                    start = time.perf_counter_ns()
                    try:
                        process = subprocess.run(cmd, cwd=ROOT, text=True, capture_output=True, timeout=12)
                        report = json.loads(process.stdout) if process.stdout else None
                        row = {"returncode": process.returncode, "timeout": False,
                               "stdout_sha256": sha(process.stdout.encode()), "stderr": process.stderr.strip()}
                    except subprocess.TimeoutExpired as exc:
                        report = None
                        row = {"returncode": None, "timeout": True, "stdout_sha256": None,
                               "stderr": str(exc.stderr)}
                    if report is not None:
                        scalar = report.get("scalar")
                        if scalar is not None:
                            row["independent_answer_valid"] = prior.mul(scalar) == (qx, qy)
                            assert row["independent_answer_valid"]
                        row["result"] = report
                    row.update(target=target, replicate=replicate, arm=arm, seed=seed(target, replicate),
                               q=[qx, qy], wall_ns=time.perf_counter_ns() - start,
                               cpu_ns=round((child_cpu() - before) * 1e9))
                    if report is not None and arm != "bsgs" and report["status"] == "solved":
                        row["independent_seed_rows_valid"] = verify_seed_rows(report)
                    stream.write(json.dumps(row, separators=(",", ":")) + "\n")
                    stream.flush()
                    os.fsync(stream.fileno())
    manifest["raw_sha256"] = sha(raw.read_bytes())
    with raw.open("rb") as source, packed.open("wb") as target:
        with gzip.GzipFile(fileobj=target, mode="wb", filename="", mtime=0, compresslevel=9) as archive:
            while data := source.read(1 << 20):
                archive.write(data)
    manifest["compressed_sha256"] = sha(packed.read_bytes())
    (HERE / "MANIFEST.json").write_text(json.dumps(manifest, indent=2) + "\n")
    raw.unlink()
    print("M31 power-anchor panel complete")


if __name__ == "__main__":
    main()
