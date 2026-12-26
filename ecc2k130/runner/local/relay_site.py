#!/usr/bin/env python3
"""Relay the local endpoint's accepted batches to ecc-challenges.com.

Reads the write-once batches the local NAS endpoint archived for one run and
forwards the exact bytes to the site's v1 API with the contributor's API key,
in offset order.  Each pending POST is journaled before it goes out and
retried byte-identically until acknowledged — the legacy_relay.py contract —
so a crash, a lost reply, or an outage never rewrites or skips a batch.

The run must already be enrolled on the site for this key.  The site assigns
run IDs at registration and a walker's seeds are bound to the ID it walked
under (record seeds carry it in the top 16 bits and the site checks them), so
a pre-existing run like 40130 needs an operator enrollment on the destination
before this relay can start — the same step legacy_relay.py requires.  Use
--register-new only to start a fresh site run: it prints the assigned ID and
the walker must be (re)started with --run-id set to it; nothing is relayed.

The API key lives in ~/.config/ecc-challenges/api-key (mode 0600, created by
`ecc login` or the dashboard) unless ECC_API_KEY_FILE points elsewhere.
Relay state lives on the NAS beside the archive, so the relay can be resumed
from any machine that can see it.
"""

from __future__ import annotations

import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import sys
import time
import urllib.error
import urllib.request
import uuid

DEFAULT_API = "https://ecc-challenges.com"
CAMPAIGN = "ecc2k-130"
WALK_ID = "certicom-ecc2k130-frobenius-v1"
DP_WEIGHT = 32
MAX_BATCH_BYTES = 1024 * 1024
BATCH_NAME = re.compile(r"^(\d{16})-([0-9a-f]{64})\.bin$")


def log(message: str) -> None:
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), message, flush=True)


class Rejected(RuntimeError):
    def __init__(self, status: int, detail: str, retry_after: int | None = None):
        super().__init__(f"site HTTP {status}: {detail}")
        self.status, self.retry_after = status, retry_after


class Site:
    def __init__(self, url: str, key: str):
        self.url = url.rstrip("/")
        self.key = key

    def request(self, method: str, path: str, data: bytes | None = None,
                content_type: str = "application/octet-stream", timeout: int = 120):
        headers = {"Authorization": "Bearer " + self.key,
                   "X-Campaign-Id": CAMPAIGN,
                   "User-Agent": "ecc2k130-nas-relay/1"}
        if data is not None:
            headers["Content-Type"] = content_type
        req = urllib.request.Request(self.url + path, data=data, headers=headers, method=method)
        try:
            with urllib.request.urlopen(req, timeout=timeout) as response:
                body = response.read()
                if response.headers.get("Content-Type", "").startswith("application/json"):
                    return json.loads(body)
                return body
        except urllib.error.HTTPError as exc:
            detail = "request refused"
            retry_after = exc.headers.get("Retry-After") if exc.headers else None
            try:
                parsed = json.loads(exc.read())
                detail = parsed.get("error", detail)
            except Exception:
                pass
            raise Rejected(exc.code, detail,
                           int(retry_after) if retry_after and retry_after.isdigit() else None) from None


def load_api_key(explicit: str | None) -> str:
    path = Path(explicit or os.environ.get("ECC_API_KEY_FILE")
                 or Path.home() / ".config" / "ecc-challenges" / "api-key")
    if not path.is_file():
        raise SystemExit(
            f"no API key at {path}; create one at https://ecc-challenges.com "
            "(dashboard or `ecc keys create`) and save it there")
    key = path.read_text().strip()
    if len(key) < 16:
        raise SystemExit(f"API key at {path} looks too short")
    return key


def register_new(site: Site) -> int:
    result = site.request("POST", "/v1/register", b"",
                          content_type="application/json")  # body unused; header-driven
    # The register route wants no body and reads its inputs from headers;
    # urllib sends none of ours, so use the documented header set directly.
    return int(result["run_id"])


def enroll_status(site: Site, run_id: int) -> dict:
    """GET the run; a 401/404 means the operator has not enrolled it yet."""
    return site.request("GET", f"/v1/runs/{run_id}")


def archive_batches(nas_root: Path, run_id: int) -> list[tuple[int, Path, str]]:
    directory = nas_root / "archive" / "runs" / f"{run_id:05d}" / "batches"
    if not directory.is_dir():
        raise SystemExit(f"no archive for run {run_id} under {directory}")
    found = []
    for item in sorted(directory.iterdir()):
        match = BATCH_NAME.fullmatch(item.name)
        if not match:
            continue
        offset, digest = int(match[1]), match[2]
        found.append((offset, item, digest))
    found.sort()
    return found


def atomic_bytes(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    fd = os.open(tmp, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
    try:
        os.write(fd, data)
        os.fsync(fd)
    finally:
        os.close(fd)
    os.replace(tmp, path)


def check_dp32(data: bytes, run_id: int) -> None:
    if not data or len(data) % 32:
        raise RuntimeError("incomplete record")
    for pos in range(0, len(data), 32):
        seed = int.from_bytes(data[pos:pos + 8], "little")
        x = int.from_bytes(data[pos + 8:pos + 32], "little")
        if seed >> 48 != run_id:
            raise RuntimeError("source run changed; preserve and enroll before continuing")
        if x >> 131 or x.bit_count() > DP_WEIGHT or x.bit_count() & 1:
            raise RuntimeError("source contains an invalid DP32 encoding")


def relay(site: Site, nas_root: Path, run_id: int, local_state: Path | None,
          once: bool) -> int:
    root = nas_root / "relay" / f"{run_id:05d}"
    root.mkdir(parents=True, exist_ok=True)
    lock = (root / "relay.lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)

    state_path = root / "relay-state.json"
    if state_path.exists():
        state = json.loads(state_path.read_text())
        if state.get("run_id") != run_id:
            raise SystemExit("relay state belongs to a different run")
    else:
        try:
            remote = enroll_status(site, run_id)
        except Rejected as exc:
            raise SystemExit(
                f"site run {run_id} is not enrolled for this key ({exc}); enroll the "
                "existing run ID on ecc-challenges.com first (the operator step "
                "legacy_relay.py requires), or use --register-new for a fresh run") from None
        if int(remote["cursor"]) != 0:
            raise SystemExit(
                f"site run {run_id} has data (cursor {remote['cursor']}) but no local "
                "relay journal; reconcile before relaying")
        if int(remote.get("dp_weight", DP_WEIGHT)) != DP_WEIGHT:
            raise SystemExit(f"site run {run_id} is registered at a different DP weight")
        state = {"run_id": run_id, "cursor": 0, "pending": None,
                 "enrolled_at": int(time.time())}
        atomic_bytes(state_path, json.dumps(state, sort_keys=True).encode())

    def save() -> None:
        atomic_bytes(state_path, json.dumps(state, sort_keys=True).encode())

    last_heartbeat = 0.0
    while True:
        try:
            pending = state["pending"]
            if pending is None:
                for offset, path, digest in archive_batches(nas_root, run_id):
                    if offset < state["cursor"]:
                        continue
                    data = path.read_bytes()
                    if hashlib.sha256(data).hexdigest() != digest or len(data) % 32:
                        raise RuntimeError(f"archived batch {path.name} does not match its receipt")
                    if len(data) > MAX_BATCH_BYTES:
                        raise RuntimeError(f"archived batch {path.name} exceeds the site limit")
                    check_dp32(data, run_id)
                    atomic_bytes(root / "pending.bin", data)
                    state["pending"] = {"file": path.name, "offset": offset,
                                        "length": len(data),
                                        "sha256": hashlib.sha256(data).hexdigest()}
                    save()
                    break
            if state["pending"] is not None:
                pending = state["pending"]
                data = (root / "pending.bin").read_bytes()
                if len(data) != pending["length"] or \
                        hashlib.sha256(data).hexdigest() != pending["sha256"]:
                    raise RuntimeError("pending journal digest mismatch; preserve and review")
                reply = site.request("POST", f"/v1/runs/{run_id}/dps?offset={pending['offset']}", data)
                expected = pending["offset"] + pending["length"]
                if int(reply["cursor"]) != expected and not reply.get("duplicate"):
                    raise RuntimeError("unexpected remote cursor; preserve pending journal")
                if reply.get("duplicate") and int(reply["cursor"]) != state["cursor"]:
                    raise RuntimeError("duplicate ack at an unexpected cursor; review")
                state["cursor"] = max(state["cursor"], expected)
                state["pending"] = None
                state["acknowledged_at"] = int(time.time())
                save()
                (root / "pending.bin").unlink(missing_ok=True)
                log(f"run {run_id}: acknowledged batch at offset {pending['offset']} "
                    f"({pending['length']} bytes); cursor={state['cursor']}")
                continue
            # Drained: keep the site copy of the walk current, then idle.
            if local_state is not None:
                # server.py stores checkpoints under str(run_id), unpadded.
                checkpoints = sorted((local_state / "checkpoints" / str(run_id)).glob("*.ck"),
                                     key=lambda p: p.stat().st_mtime_ns, reverse=True)
                if checkpoints and state.get("checkpoint_cursor") != state["cursor"]:
                    data = checkpoints[0].read_bytes()
                    reply = site.request(
                        "POST", f"/v1/runs/{run_id}/checkpoint?offset={state['cursor']}", data)
                    state["checkpoint_cursor"] = state["cursor"]
                    state["checkpoint_sha256"] = hashlib.sha256(data).hexdigest()
                    save()
                    log(f"run {run_id}: checkpoint relayed at cursor {state['cursor']}")
            if time.time() - last_heartbeat >= 300:
                try:
                    site.request("POST", "/v1/heartbeat", b"", content_type="application/json")
                    last_heartbeat = time.time()
                except Rejected:
                    pass
            if once:
                return 0
            time.sleep(10)
        except Rejected as exc:
            if exc.status in (429, 503):
                wait = exc.retry_after if exc.retry_after is not None else 60
                log(f"run {run_id}: site pressure ({exc}); retrying in {wait}s")
                time.sleep(wait)
            elif exc.status in (400, 401, 403, 409):
                # Persistent refusals: the key, the enrollment, or our bytes
                # are wrong.  Retrying identical data cannot fix them.
                raise SystemExit(
                    f"run {run_id}: site refused the batch ({exc}); preserve the "
                    "journal and review before restarting") from None
            else:
                log(f"run {run_id}: {exc}; preserving pending journal, retrying in 30s")
                time.sleep(30)
        except (OSError, urllib.error.URLError, TimeoutError) as exc:
            # Network or NAS hiccups are transient; the journal makes the
            # retry byte-identical.
            log(f"run {run_id}: {type(exc).__name__}: {exc}; preserving pending "
                "journal, retrying in 30s")
            time.sleep(30)
        # RuntimeError (digest mismatch, journal disagreement, corrupt source)
        # propagates: the relay stops instead of retrying data it cannot fix.


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nas-root", type=Path, required=True,
                        help="the local endpoint's NAS root (archive lives here)")
    parser.add_argument("--run-id", type=int, help="enrolled run to relay")
    parser.add_argument("--local-state", type=Path, default=None,
                        help="local endpoint state dir, for relaying checkpoints")
    parser.add_argument("--api-url", default=os.environ.get("ECC_API_URL", DEFAULT_API))
    parser.add_argument("--api-key-file", default=None)
    parser.add_argument("--register-new", action="store_true",
                        help="register a fresh site run and print its ID; relay nothing")
    parser.add_argument("--once", action="store_true", help="relay what is pending, then exit")
    args = parser.parse_args(argv)

    site = Site(args.api_url, load_api_key(args.api_key_file))
    if args.register_new:
        # The register route is header-driven; send the documented headers.
        req = urllib.request.Request(
            site.url + "/v1/register", data=b"", method="POST",
            headers={"Authorization": "Bearer " + site.key,
                     "X-Campaign-Id": CAMPAIGN,
                     "X-Walk-Id": WALK_ID,
                     "X-Dp-Weight": str(DP_WEIGHT),
                     "X-Registration-Id": str(uuid.uuid4()),
                     "User-Agent": "ecc2k130-nas-relay/1"})
        try:
            with urllib.request.urlopen(req, timeout=120) as response:
                result = json.loads(response.read())
        except urllib.error.HTTPError as exc:
            raise SystemExit(f"registration failed: HTTP {exc.code}") from None
        run_id = int(result["run_id"])
        print(json.dumps({"run_id": run_id, "campaign": result.get("campaign"),
                          "walk_id": result.get("walk_id"), "dp_weight": result.get("dp_weight")},
                         sort_keys=True))
        print(f"start a walker with --run-id {run_id} and register it with the "
              "local endpoint under the same ID", file=sys.stderr)
        return 0
    if args.run_id is None:
        parser.error("--run-id is required unless --register-new is given")
    return relay(site, args.nas_root, args.run_id, args.local_state, args.once)


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except KeyboardInterrupt:
        raise SystemExit(130)
    except SystemExit:
        raise
    except Exception as exc:
        print(f"relay stopped ({type(exc).__name__}: {exc})", file=sys.stderr)
        raise SystemExit(1)
