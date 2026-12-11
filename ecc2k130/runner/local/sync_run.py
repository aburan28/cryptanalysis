#!/usr/bin/env python3
"""Mirror a running walker's DP corpus to the local endpoint (and the NAS).

The walker (ec2k-gpu walk) keeps appending 32-byte records to dps.bin and
rewriting state.ck; this supervisor uploads whole records and checkpoints to
the local endpoint on an interval, through the same client code path as the
public worker image (client.py), and never touches the walker's files.  On
first use it registers with the endpoint, which assigns the run ID; set
ECC_EXPECT_RUN_ID so a mismatch with the walker's own --run-id aborts
instead of poisoning the corpus (record seeds carry the run ID in their top
16 bits and the endpoint checks them).

State (state.json, cursors) lives beside dps.bin, exactly like the public
worker; a restart resumes from it.  The endpoint archives every accepted
batch write-once on the NAS, so the walker's machine is not the only copy.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
import sys
import time

HERE = Path(__file__).resolve().parent
PUBLIC = HERE.parent / "public"
if str(PUBLIC) not in sys.path:
    sys.path.insert(0, str(PUBLIC))

from client import (API, CAMPAIGN, DP_WEIGHT, WALK_ID,  # noqa: E402
                    atomic_json, ensure_identity, log, upload_checkpoint, upload_dps)


def register_first(api: API, root: Path) -> dict:
    """Register with the endpoint unless this run already has its identity.

    Unlike ensure_identity, existing walk data without a state.json is
    allowed: that is the expected shape when adopting a walker that started
    before the endpoint existed.  The endpoint must assign the ID the walker
    is already walking under, or the records cannot be validated.
    """
    state_path = root / "state.json"
    if state_path.is_file():
        return json.loads(state_path.read_text())
    config = api.request("GET", "/v1/config")
    if (config.get("campaign"), config.get("walk_id"), config.get("dp_weight"),
            config.get("record_bytes")) != (CAMPAIGN, WALK_ID, DP_WEIGHT, 32):
        raise RuntimeError("endpoint campaign or record format is incompatible")
    if not api.join_token:
        raise ValueError("ECC_JOIN_TOKEN is required for first registration")
    result = api.request("POST", "/v1/register", b"")
    run_id = int(result["run_id"])
    expected = os.environ.get("ECC_EXPECT_RUN_ID", "")
    if expected and run_id != int(expected):
        raise RuntimeError(
            f"endpoint assigned run {run_id} but the walker walks {expected}; "
            "point the endpoint's --run-id-start at the walker's run ID and "
            "reserve the ID, or restart the walker under the assigned ID")
    state = {"run_id": run_id, "token": result["token"],
             "remote_cursor": 0, "uploaded_local": 0}
    atomic_json(state_path, state)
    log(f"registered run {run_id} with the local endpoint")
    return state


def establish_identity(api: API, root: Path, retry_sleep: float = 15.0) -> dict:
    """Register/adopt the run, tolerating an endpoint that is not up yet.

    The endpoint may still be binding (its NAS initialization is slow) when
    the sync starts, so the identity phase retries instead of exiting and
    letting a supervisor restart the whole process.
    """
    while True:
        try:
            register_first(api, root)
            return ensure_identity(api, root)
        except Exception as exc:
            log(f"endpoint not ready ({type(exc).__name__}: {exc}); "
                f"retrying in {retry_sleep:g}s")
            time.sleep(retry_sleep)


def main() -> int:
    root = Path(os.environ.get("ECC_STATE_DIR", "."))
    api = API(os.environ["ECC_API_URL"], os.environ.get("ECC_JOIN_TOKEN", ""))
    state = establish_identity(api, root)
    interval = max(10, int(os.environ.get("ECC_UPLOAD_SECONDS", "60")))
    log(f"run {api.run_id}: mirroring {root} to {api.url} every {interval}s")
    while True:
        try:
            upload_dps(api, root, state)
            upload_checkpoint(api, root, state)
        except Exception as exc:
            # The walker keeps walking; the endpoint keeps what it accepted.
            log(f"run {api.run_id}: sync pending ({type(exc).__name__}: {exc})")
        time.sleep(interval)


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except KeyboardInterrupt:
        raise SystemExit(130)
    except Exception as exc:
        print(f"local sync failed ({type(exc).__name__}: {exc})", file=sys.stderr)
        raise SystemExit(1)
