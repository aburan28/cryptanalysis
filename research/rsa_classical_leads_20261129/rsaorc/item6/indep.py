"""Independent helpers for the round-3 check (item 6).  Does not import tools/rsa_oracle.
local development check, not a benchmark record, [pcc:unverified].  Deterministic: no random draws."""
import gzip, hashlib, math, struct
import numpy as np

LN10 = math.log(10.0)
DELAYED = {"bad_header", "zero_early", "no_zero", "short_pad"}   # planted delay classes (VERIFY.md round 2)
CLASSES = ["valid", "bad_header", "zero_early", "no_zero", "short_pad", "other_len", "empty_msg"]


def load_raw(path):
    """Layout: b'RSAORC1\\n', u32 n, u32 k, k x (u8 len, name 'server/class'), then n rounds of
    k int32 times, k response bytes, k position bytes (read from run_panel.save_raw / VERIFY.md round 1)."""
    data = gzip.open(path, "rb").read()
    assert data[:8] == b"RSAORC1\n"
    n, k = struct.unpack("<II", data[8:16])
    off, cells = 16, []
    for _ in range(k):
        ln = data[off]
        cells.append(tuple(data[off + 1:off + 1 + ln].decode().split("/", 1)))
        off += 1 + ln
    dt = np.dtype([("t", "<i4", (k,)), ("r", "u1", (k,)), ("p", "u1", (k,))])
    assert len(data) - off == n * dt.itemsize
    arr = np.frombuffer(data, dtype=dt, count=n, offset=off)
    return {"n": n, "cells": cells, "t": arr["t"].astype(np.int64), "r": arr["r"], "p": arr["p"]}


def log10_erfc(x):
    """log10 of erfc(x), x >= 0; continued fraction (backward) for x >= 2, math.erfc below."""
    if x < 2.0:
        return math.log10(math.erfc(x))
    f = x
    for j in range(400, 0, -1):
        f = x + (j / 2.0) / f
    # erfc(x) = exp(-x^2) / (sqrt(pi) * f)
    return (-x * x - math.log(math.sqrt(math.pi) * f)) / LN10


def mw(x, y):
    """two-sided Mann-Whitney, average ranks, tie and continuity corrected normal approximation."""
    x = np.asarray(x, float); y = np.asarray(y, float)
    n1, n2 = len(x), len(y)
    allv = np.concatenate([x, y])
    u, inv, cnt = np.unique(allv, return_inverse=True, return_counts=True)
    cum = np.cumsum(cnt)
    avg = cum - (cnt - 1) / 2.0           # average rank of each distinct value
    ranks = avg[inv]
    U = ranks[:n1].sum() - n1 * (n1 + 1) / 2.0
    N = n1 + n2
    mu = n1 * n2 / 2.0
    tie = float(((cnt ** 3 - cnt).sum())) / (N * (N - 1.0))
    var = n1 * n2 / 12.0 * ((N + 1.0) - tie)
    d = abs(U - mu)
    z = 0.0 if d == 0 else max(d - 0.5, 0.0) / math.sqrt(var)
    z = math.copysign(z, U - mu)
    lp = 0.0 if z == 0 else log10_erfc(abs(z) / math.sqrt(2.0))
    return {"U": U, "z": z, "log10_p": lp, "median_diff": float(np.median(x) - np.median(y))}


def sha256(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()
