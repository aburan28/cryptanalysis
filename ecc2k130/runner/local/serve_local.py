#!/usr/bin/env python3
"""Run the ECC2K-130 contributor gateway with local (NAS) durable storage.

server.Gateway is reused unchanged: same HTTP protocol, same SQLite index,
same staging layout as the public gateway, so the public worker image and
every tool that speaks its /v1 API work against this endpoint as-is.  Only
the seed registry differs — a file-backed LocalRegistry on the NAS — and a
backup thread copies the index and the checkpoints to the NAS, because the
mount cannot host SQLite itself (every journal mode fails under CIFS
cache=strict/nounix).

Layout:
  --state     (local disk)  gateway.sqlite3, batches/ staging, checkpoints/
  --nas-root  (NAS)         config.json, reservations/, archive/, backup/

The DP records themselves are archived write-once on the NAS before the
gateway acknowledges an upload, so no batch survives acceptance only on the
local machine.  Keep --run-id-start/end pinned: the gateway records them in
its index and refuses a different range on restart.
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path
import shutil
import sqlite3
import sys
import threading
import time

HERE = Path(__file__).resolve().parent
PUBLIC = HERE.parent / "public"
if str(PUBLIC) not in sys.path:
    sys.path.insert(0, str(PUBLIC))
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from server import Gateway  # noqa: E402
from local_registry import LocalRegistry  # noqa: E402


def log(message: str) -> None:
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), message, flush=True)


def backup_once(state: Path, nas_root: Path) -> None:
    """Copy a consistent index snapshot and the current checkpoints to NAS."""
    backup = nas_root / "backup"
    backup.mkdir(parents=True, exist_ok=True)
    source = sqlite3.connect(state / "gateway.sqlite3", timeout=30)
    try:
        target_path = backup / "gateway.sqlite3"
        tmp = backup / "gateway.sqlite3.tmp"
        target = sqlite3.connect(tmp)
        try:
            source.backup(target)
            target.close()
            os.replace(tmp, target_path)
        finally:
            target.close()
    finally:
        source.close()
    checkpoints = state / "checkpoints"
    if checkpoints.is_dir():
        for item in sorted(checkpoints.glob("*.ck")):
            target = backup / "checkpoints" / item.parent.name / item.name
            target.parent.mkdir(parents=True, exist_ok=True)
            if not target.exists() or target.stat().st_size != item.stat().st_size:
                shutil.copyfile(item, target)


class BackupThread(threading.Thread):
    daemon = True

    def __init__(self, state: Path, nas_root: Path, interval: int):
        super().__init__(name="nas-backup")
        self.state, self.nas_root, self.interval = state, nas_root, interval
        self.failures = 0

    def run(self) -> None:
        while True:
            time.sleep(self.interval)
            try:
                backup_once(self.state, self.nas_root)
                if self.failures:
                    log(f"NAS backup recovered after {self.failures} failures")
                self.failures = 0
            except Exception as exc:
                self.failures += 1
                log(f"NAS backup failed ({type(exc).__name__}: {exc}); will retry")


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--state", type=Path, required=True,
                        help="local state directory (SQLite index, staging, checkpoints)")
    parser.add_argument("--nas-root", type=Path, required=True,
                        help="NAS directory holding the registry, archive and backups")
    parser.add_argument("--bind", default="127.0.0.1",
                        help="listen address (default localhost only)")
    parser.add_argument("--port", type=int, default=8090)
    parser.add_argument("--run-id-start", type=int, required=True)
    parser.add_argument("--run-id-end", type=int, required=True)
    parser.add_argument("--backup-every", type=int, default=300,
                        help="seconds between NAS backups (0 disables)")
    args = parser.parse_args(argv)

    join_token = os.environ.get("ECC_PUBLIC_JOIN_TOKEN", "")
    if len(join_token) < 24:
        parser.error("ECC_PUBLIC_JOIN_TOKEN must contain at least 24 characters")
    if not 1 <= args.run_id_start <= args.run_id_end <= 65535:
        parser.error("run ID range must fit in 1..65535")

    args.state.mkdir(parents=True, exist_ok=True)
    registry = LocalRegistry(args.nas_root,
                             os.environ.get("ECC_LOCAL_STREAM_ID", "nas-dp-endpoint-v1"))
    registry.ready()
    server = Gateway((args.bind, args.port), args.state, args.run_id_start,
                     args.run_id_end, join_token, registry)

    if args.backup_every > 0:
        BackupThread(args.state, args.nas_root, args.backup_every).start()
        log(f"NAS backup every {args.backup_every}s -> {args.nas_root / 'backup'}")

    log(f"local DP endpoint listening on {args.bind}:{args.port}; "
        f"state={args.state}; nas={args.nas_root}; runs={args.run_id_start}..{args.run_id_end}")
    try:
        server.serve_forever(poll_interval=0.5)
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
