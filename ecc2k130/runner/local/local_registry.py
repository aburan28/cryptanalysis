"""File-backed run-ID registry and write-once batch archive for the local
NAS DP endpoint.

server.Gateway talks to its registry only through ready(), reserve(),
archive_batch() and fetch_batch(); S3Registry implements that surface with
conditional S3 writes.  This implementation keeps the same semantics on a
CIFS/NAS mount: reservations and archive objects are plain files created with
O_CREAT|O_EXCL, which the mount creates atomically, so a reserved run ID and
an archived batch can never be silently replaced.

SQLite does not work on this mount at all (every journal mode fails with
"database is locked" under cache=strict/nounix CIFS), so nothing here uses a
database.  The gateway's own index stays on local disk; serve_local.py backs
it up to the NAS so the endpoint survives this machine.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import sys
import time
from pathlib import Path

PUBLIC = Path(__file__).resolve().parents[1] / "public"
if str(PUBLIC) not in sys.path:
    sys.path.insert(0, str(PUBLIC))

from seed_registry import RegistryError  # noqa: E402  (same class server.py catches)

CAMPAIGN = "ecc2k-130"
STREAM_ID_RE = re.compile(r"[a-zA-Z0-9_-]{8,64}")


def _atomic_write(path: Path, data: bytes) -> None:
    """Write-then-rename, the durable primitive the mount does support."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + f".tmp{os.getpid()}")
    try:
        fd = os.open(tmp, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
        try:
            os.write(fd, data)
            os.fsync(fd)
        finally:
            os.close(fd)
        os.replace(tmp, path)
        dfd = os.open(path.parent, os.O_RDONLY)
        try:
            os.fsync(dfd)
        finally:
            os.close(dfd)
    finally:
        tmp.unlink(missing_ok=True)


class LocalRegistry:
    """S3Registry-compatible surface over a NAS directory.

    root/
      config.json                      readiness + stream identity
      reservations/run-<id>.json       one file per reserved run ID
      archive/runs/<id>/batches/       write-once DP batch objects, named
                                       <offset:016d>-<sha256>.bin exactly
                                       like the S3 keys they stand in for
    """

    def __init__(self, root: Path, stream_id: str):
        if not STREAM_ID_RE.fullmatch(stream_id or ""):
            raise RegistryError("a short ECC_LOCAL_STREAM_ID (8-64 chars) is required")
        self.root = Path(root)
        self.stream_id = stream_id
        # Stands in for the bucket in the gateway's config identity rows.
        self.bucket = f"local-nas:{self.root}"
        self._initialize()

    def _initialize(self) -> None:
        config = self.root / "config.json"
        expected = {"version": 1, "state": "ready", "stream_id": self.stream_id,
                    "campaign": CAMPAIGN}
        (self.root / "reservations").mkdir(parents=True, exist_ok=True)
        (self.root / "archive" / "runs").mkdir(parents=True, exist_ok=True)
        if config.exists():
            try:
                got = json.loads(config.read_text())
            except (OSError, ValueError) as exc:
                raise RegistryError(f"unreadable registry config: {exc}") from exc
            for key, value in expected.items():
                if got.get(key) != value:
                    raise RegistryError(
                        f"registry {key}={got.get(key)!r} disagrees with configured {value!r}")
            return
        self.root.mkdir(parents=True, exist_ok=True)
        _atomic_write(config, json.dumps(expected, sort_keys=True).encode())

    def ready(self) -> None:
        try:
            config = json.loads((self.root / "config.json").read_text())
        except (OSError, ValueError) as exc:
            raise RegistryError("cannot read the local seed registry") from exc
        if config.get("version") != 1 or config.get("state") != "ready":
            raise RegistryError("local seed registry is not ready")

    def reserve(self, run_id: int) -> bool:
        """Atomically claim a run ID; False when it is already reserved."""
        if not 1 <= run_id <= 65535:
            raise RegistryError("run ID is outside the 16-bit seed namespace")
        self.ready()
        path = self.root / "reservations" / f"run-{run_id:05d}.json"
        row = {"version": 1, "run_id": run_id,
               "stream": f"local-gateway:{self.stream_id}:run{run_id}",
               "started": True, "active_owner": f"local-gateway:{self.stream_id}:run{run_id}",
               "checkpoint_floor": 0, "created_at": time.time()}
        try:
            fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
            try:
                os.write(fd, json.dumps(row, sort_keys=True).encode())
                os.fsync(fd)
            finally:
                os.close(fd)
            return True
        except FileExistsError:
            return False
        except OSError as exc:
            raise RegistryError("cannot reserve a local seed identity") from exc

    def batch_key(self, run_id: int, offset: int, digest: str) -> str:
        if not 1 <= run_id <= 65535 or offset < 0 or offset % 32:
            raise RegistryError("invalid local batch identity")
        if not re.fullmatch(r"[0-9a-f]{64}", digest):
            raise RegistryError("invalid local batch digest")
        return (f"local-nas-archive:{self.stream_id}/runs/{run_id:05d}/batches/"
                f"{offset:016d}-{digest}.bin")

    def _batch_path(self, run_id: int, offset: int, digest: str) -> Path:
        self.batch_key(run_id, offset, digest)  # validates the identity
        return (self.root / "archive" / "runs" / f"{run_id:05d}" / "batches"
                / f"{offset:016d}-{digest}.bin")

    def fetch_batch(self, run_id: int, offset: int, digest: str, size: int) -> bytes:
        path = self._batch_path(run_id, offset, digest)
        try:
            data = path.read_bytes()
        except OSError as exc:
            raise RegistryError("cannot read the durable local batch") from exc
        if len(data) != size or hashlib.sha256(data).hexdigest() != digest:
            raise RegistryError("durable local batch does not match its receipt")
        return data

    def archive_batch(self, run_id: int, offset: int, data: bytes) -> str:
        """Write-once archive of an accepted batch, S3 PutObject semantics.

        A repeat of the exact object is a success; a different body under the
        same identity is refused, so the archive can never disagree with the
        receipt the gateway acknowledged.
        """
        digest = hashlib.sha256(data).hexdigest()
        path = self._batch_path(run_id, offset, digest)
        path.parent.mkdir(parents=True, exist_ok=True)
        try:
            fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o400)
            try:
                os.write(fd, data)
                os.fsync(fd)
            finally:
                os.close(fd)
            return self.batch_key(run_id, offset, digest)
        except FileExistsError:
            try:
                if path.read_bytes() == data:
                    return self.batch_key(run_id, offset, digest)
            except OSError as exc:
                raise RegistryError("cannot verify the existing local batch") from exc
            raise RegistryError("local batch identity holds different bytes") from None
        except OSError as exc:
            raise RegistryError("cannot archive the local DP batch") from exc
