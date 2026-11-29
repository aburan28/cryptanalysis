#!/usr/bin/env python3
"""RSAORC timing detector (Marvin-style classes, non-parametric tests).

SCOPE: refuses any host that is not a loopback address.  Test servers and
throwaway keys only (tools/rsa_oracle/README.md).

What it does
  1. connects to one or more servers (cells = server x ciphertext class),
  2. builds the probe classes below as c = m^e mod N for crafted padded
     blocks m (fresh random padding bytes per query),
  3. runs ROUNDS: in each round every cell is queried once, in a seeded random
     order, and the round-trip is timed with time.perf_counter_ns (send of the
     257-byte request through receipt of the 1-byte response),
  4. tests every pair of classes within a server (Mann-Whitney U, Bonferroni
     over the pairs of that family), every same-class pair across servers
     (the A/A family), and a Friedman rank test across classes with rounds as
     blocks.  Verdict "distinguishable" only if a Bonferroni-adjusted pairwise
     p < ALPHA = 0.001.

All randomness comes from a seed manifest (seeds.json, policy
isogeny-labs/experiment-seeds/v1): the detector looks up a named logical
stream and refuses to run if the stream was not frozen in the manifest.
"""
from __future__ import annotations

import gc
import hashlib
import ipaddress
import itertools
import json
import os
import random
import socket
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rsaorc_stats as st  # noqa: E402

E = 65537
K = 256
ALPHA = 0.001
L_MSG = 32
L_OTHER = 100

CLASSES = ["valid", "bad_header", "zero_early", "no_zero", "short_pad", "other_len", "empty_msg"]
CLASS_DOC = {
    "valid": "00 02 PS(nonzero, 190 B) 00 msg(32 B): conformant",
    "bad_header": "first byte nonzero (below N's top byte), second byte != 02",
    "zero_early": "00 02 00 msg: zero separator immediately after the header (empty PS)",
    "no_zero": "00 02 then 254 nonzero bytes: no separator",
    "short_pad": "00 02 PS(7 nonzero) 00 msg: padding string one byte too short",
    "other_len": "conformant block with a 100-byte message instead of 32",
    "empty_msg": "conformant block with a zero-length message (separator is the last byte)",
}


# --------------------------------------------------------------------------
# scope guard and seeds
# --------------------------------------------------------------------------
def assert_loopback(host: str) -> None:
    infos = socket.getaddrinfo(host, None)
    for info in infos:
        if not ipaddress.ip_address(info[4][0]).is_loopback:
            raise SystemExit(f"refusing non-loopback host {host!r} (authorized scope: loopback test servers only)")


def derive_seed(base_seed: int, stream: str) -> int:
    h = hashlib.sha256(f"isogeny-labs/experiment-seeds/v1|{base_seed}|{stream}".encode()).digest()
    return int.from_bytes(h[:8], "big")


def seed_for(manifest: dict, stream: str) -> int:
    try:
        return int(manifest["streams"][stream])
    except KeyError:
        raise SystemExit(f"stream {stream!r} not frozen in the seed manifest; refusing to run")


# --------------------------------------------------------------------------
# ciphertext classes
# --------------------------------------------------------------------------
def _nonzero(rng: random.Random, n: int) -> bytes:
    return bytes(rng.randrange(1, 256) for _ in range(n))


def build_block(rng: random.Random, cls: str, n_top_byte: int, uniform_length: bool = False) -> bytes:
    """uniform_length (item 8): every CONFORMANT class (valid, other_len, empty_msg) carries an L_MSG = 32-byte
    message; the non-conformant classes are unchanged.  Default False reproduces the earlier classes byte for byte."""
    if cls == "valid":
        return b"\x00\x02" + _nonzero(rng, K - 3 - L_MSG) + b"\x00" + rng.randbytes(L_MSG)
    if cls == "bad_header":
        b0 = rng.randrange(1, max(2, n_top_byte))  # keeps m < N
        b1 = rng.choice([v for v in range(256) if v != 2])
        return bytes([b0, b1]) + _nonzero(rng, K - 3 - L_MSG) + b"\x00" + rng.randbytes(L_MSG)
    if cls == "zero_early":
        return b"\x00\x02\x00" + rng.randbytes(K - 3)
    if cls == "no_zero":
        return b"\x00\x02" + _nonzero(rng, K - 2)
    if cls == "short_pad":
        return b"\x00\x02" + _nonzero(rng, 7) + b"\x00" + rng.randbytes(K - 10)
    if cls == "other_len":
        l_other = L_MSG if uniform_length else L_OTHER
        return b"\x00\x02" + _nonzero(rng, K - 3 - l_other) + b"\x00" + rng.randbytes(l_other)
    if cls == "empty_msg":
        if uniform_length:
            return b"\x00\x02" + _nonzero(rng, K - 3 - L_MSG) + b"\x00" + rng.randbytes(L_MSG)
        return b"\x00\x02" + _nonzero(rng, K - 3) + b"\x00"
    raise ValueError(cls)


def encrypt_block(block: bytes, n: int) -> bytes:
    m = int.from_bytes(block, "big")
    assert m < n
    return pow(m, E, n).to_bytes(K, "big")


# --------------------------------------------------------------------------
# network
# --------------------------------------------------------------------------
class Conn:
    def __init__(self, host: str, port: int, timeout: float = 10.0):
        assert_loopback(host)
        self.addr = (host, port)
        self.timeout = timeout
        self.sock = None
        self.connect()

    def connect(self):
        if self.sock is not None:
            try:
                self.sock.close()
            except OSError:
                pass
        s = socket.create_connection(self.addr, timeout=self.timeout)
        s.setsockopt(socket.IPPROTO_TCP, socket.TCP_NODELAY, 1)
        self.sock = s

    def modulus(self) -> int:
        self.sock.sendall(b"P")
        hdr = self._read(2)
        return int.from_bytes(self._read(int.from_bytes(hdr, "big")), "big")

    def handler_log(self):
        """op 'T': (handler_ns list, spin_ns list) recorded by a server started with --handler-timing."""
        import struct
        self.sock.sendall(b"T")
        cnt = int.from_bytes(self._read(4), "little")
        body = self._read(8 * cnt)
        vals = struct.unpack(f"<{2 * cnt}I", body)
        return list(vals[0::2]), list(vals[1::2])

    def _read(self, n: int) -> bytes:
        out = b""
        while len(out) < n:
            chunk = self.sock.recv(n - len(out))
            if not chunk:
                raise ConnectionError("closed")
            out += chunk
        return out

    def query(self, ct: bytes):
        """returns (elapsed_ns, response_byte); elapsed_ns = -1 on failure."""
        req = b"C" + ct
        s = self.sock
        try:
            t0 = time.perf_counter_ns()
            s.sendall(req)
            r = s.recv(1)
            t1 = time.perf_counter_ns()
            if len(r) != 1:
                raise ConnectionError("short response")
            return t1 - t0, r[0]
        except (OSError, ConnectionError):
            try:
                self.connect()
            except OSError:
                pass
            return -1, -1


# --------------------------------------------------------------------------
# collection
# --------------------------------------------------------------------------
def collect(servers: dict, n: int, manifest: dict, arm: str, class_group: str, rep: int,
            classes=CLASSES, warmup_rounds: int = 300, chunk: int = 500, progress=None,
            class_stream_fmt: str = "rsaorc/{class_group}/{c}/{rep}", order_stream: str = None,
            server_timing: bool = False, uniform_length: bool = False) -> dict:
    """Run n rounds (n samples per cell).  `servers` maps name -> (host, port).

    The ciphertext for a class in a round is generated once from the stream
    rsaorc/<class_group>/<class>/<rep> and sent to every server (paired
    inputs); the visiting order of the cells inside a round comes from
    rsaorc/<arm>/order/<rep>.
    """
    conns = {name: Conn(h, p) for name, (h, p) in servers.items()}
    mods = {name: c.modulus() for name, c in conns.items()}
    n_mod = next(iter(mods.values()))
    if any(m != n_mod for m in mods.values()):
        raise SystemExit("servers in one arm must share the key (paired inputs)")
    top = n_mod >> (8 * (K - 1))
    cls_rng = {c: random.Random(seed_for(manifest, class_stream_fmt.format(class_group=class_group, c=c, rep=rep)))
               for c in classes}
    ord_rng = random.Random(seed_for(manifest, order_stream or f"rsaorc/{arm}/order/{rep}"))
    cells = [(s, c) for s in servers for c in classes]
    cell_idx = {cell: i for i, cell in enumerate(cells)}

    def gen_round():
        return {c: encrypt_block(build_block(cls_rng[c], c, top, uniform_length), n_mod) for c in classes}

    times = [[0] * len(cells) for _ in range(n)]   # times[round][cell]
    resp = [[0] * len(cells) for _ in range(n)]
    orders = []
    failures = 0
    gc.collect()
    gc.disable()
    cpu0, wall0 = time.process_time(), time.perf_counter()
    try:
        total = warmup_rounds + n
        r = 0
        while r < total:
            batch = min(chunk, total - r)
            cts = [gen_round() for _ in range(batch)]  # outside the timed windows
            for ct_round in cts:
                order = cells[:]
                ord_rng.shuffle(order)
                rec = r - warmup_rounds
                for cell in order:
                    srv, c = cell
                    dt, code = conns[srv].query(ct_round[c])
                    if rec >= 0:
                        i = cell_idx[cell]
                        times[rec][i] = dt
                        resp[rec][i] = code
                        if dt < 0:
                            failures += 1
                if rec >= 0:
                    orders.append([cell_idx[c] for c in order])
                r += 1
            if progress:
                progress(r - warmup_rounds if r > warmup_rounds else 0, n)
    finally:
        gc.enable()
        if not server_timing:  # with server_timing the sockets stay open until the handler logs are fetched
            for c in conns.values():
                try:
                    c.sock.close()
                except OSError:
                    pass
    out = {
        "arm": arm, "rep": rep, "n": n, "warmup_rounds": warmup_rounds, "cells": [list(c) for c in cells],
        "times_ns": times, "resp": resp, "orders": orders, "failures": failures,
        "client_cpu_s": time.process_time() - cpu0, "wall_s": time.perf_counter() - wall0,
        "n_sha256": hashlib.sha256(n_mod.to_bytes(K, "big")).hexdigest(),
    }
    if server_timing:
        out.update(_attach_server_timing(out, conns, warmup_rounds))
    for c in conns.values():
        try:
            c.sock.close()
        except OSError:
            pass
    return out


def _attach_server_timing(raw: dict, conns: dict, warmup_rounds: int) -> dict:
    """Fetch each server's handler log (op 'T') and align it with the recorded rounds.

    The server logs requests in arrival order, which is the client's send order (one connection per
    server, one request at a time), warm-up rounds first.  Entry j of a server's log after the warm-up
    belongs to the j-th query the client made to that server in the recorded rounds; the client's own
    `orders` say which cell that was.  Alignment is checked by count and is refused (all -1) when any
    query failed or a count differs."""
    cells = raw["cells"]
    n = raw["n"]
    handler = [[-1] * len(cells) for _ in range(n)]
    spin = [[-1] * len(cells) for _ in range(n)]
    status = {}
    for srv, conn in conns.items():
        h, sp = conn.handler_log()
        per_round = sum(1 for c in cells if c[0] == srv)
        expect = (warmup_rounds + n) * per_round
        if raw["failures"] or len(h) != expect:
            status[srv] = f"NOT ALIGNED: log {len(h)} entries, expected {expect}, client failures {raw['failures']}"
            continue
        j = warmup_rounds * per_round
        for r in range(n):
            for ci in raw["orders"][r]:
                if cells[ci][0] != srv:
                    continue
                handler[r][ci] = h[j]
                spin[r][ci] = sp[j]
                j += 1
        status[srv] = f"aligned: {len(h)} entries"
    return {"srv_handler_ns": handler, "srv_spin_ns": spin, "srv_timing_status": status}


# --------------------------------------------------------------------------
# analysis
# --------------------------------------------------------------------------
def _col(raw, i):
    return [row[i] for row in raw["times_ns"] if row[i] >= 0]


def _pair(raw, a, b, m, expected=None):
    ia, ib = raw["cells"].index(list(a)), raw["cells"].index(list(b))
    r = st.mann_whitney(_col(raw, ia), _col(raw, ib))
    padj, lpadj = st.bonferroni(r["p"], r["log10_p"], m)
    out = {"a": "/".join(a), "b": "/".join(b), "n_a": r["n1"], "n_b": r["n2"], "z": r["z"], "theta": r["theta"],
           "p": r["p"], "log10_p": r["log10_p"], "p_adj": padj, "log10_p_adj": lpadj,
           "median_diff_ns": r["median_diff_ns"], "flagged": padj < ALPHA}
    if expected is not None:
        out["expected_flag"] = expected
    return out


def _friedman_for(raw, server, classes):
    idx = [raw["cells"].index([server, c]) for c in classes]
    rows = [[row[i] for i in idx] for row in raw["times_ns"] if all(row[i] >= 0 for i in idx)]
    r = st.friedman(rows)
    r["classes"] = list(classes)
    return r


PRIMARY_DELAYED = ("bad_header", "zero_early", "no_zero", "short_pad")  # bad-padding classes (planted mode)


def pooled_test(raw: dict, server: str, delayed=PRIMARY_DELAYED) -> dict:
    """PRIMARY test (item 7): one two-sided Mann-Whitney U of all samples of the `delayed` classes against all
    samples of the other classes of one server, tested at alpha = ALPHA with no multiplicity correction (it is the
    only primary test).  theta = P(delayed > not delayed) + 0.5 P(tie).  Samples within a round are not independent
    across classes; the test treats them as independent, as preregistered."""
    classes = []
    for s_, c in raw["cells"]:
        if s_ == server and c not in classes:
            classes.append(c)
    xs, ys = [], []
    for c in classes:
        col = _col(raw, raw["cells"].index([server, c]))
        (xs if c in delayed else ys).extend(col)
    r = st.mann_whitney(xs, ys)
    return {"delayed_classes": [c for c in classes if c in delayed],
            "not_delayed_classes": [c for c in classes if c not in delayed],
            "n_delayed": r["n1"], "n_not": r["n2"], "z": r["z"], "theta": r["theta"], "p": r["p"],
            "log10_p": r["log10_p"], "median_diff_ns": r["median_diff_ns"], "alpha": ALPHA,
            "flagged": r["p"] < ALPHA}


def server_timing_summary(raw: dict, server: str, delayed=PRIMARY_DELAYED) -> dict:
    """Server-side handler and spin times (ns) pooled over delayed vs not-delayed classes, per class, and the
    server-side realised shift = median(handler | delayed) - median(handler | not delayed)."""
    if "srv_handler_ns" not in raw:
        return None
    cells = raw["cells"]
    acc = {"handler": {True: [], False: []}, "spin": {True: [], False: []}}
    per_class = {}
    for i, (s_, c) in enumerate(cells):
        if s_ != server:
            continue
        h = [row[i] for row in raw["srv_handler_ns"] if row[i] >= 0]
        sp = [row[i] for row in raw["srv_spin_ns"] if row[i] >= 0]
        acc["handler"][c in delayed].extend(h)
        acc["spin"][c in delayed].extend(sp)
        per_class[c] = {"n": len(h), "handler_median_ns": st.median(h) if h else None,
                        "spin_median_ns": st.median(sp) if sp else None}
    out = {"per_class": per_class}
    for kind in ("handler", "spin"):
        d, nd = acc[kind][True], acc[kind][False]
        if d and nd:
            out[kind] = {"delayed_median_ns": st.median(d), "not_delayed_median_ns": st.median(nd),
                         "shift_ns": st.median(d) - st.median(nd), "n_delayed": len(d), "n_not": len(nd)}
    return out


def analyze(raw: dict, expected_pairs=None, primary: bool = False) -> dict:
    """expected_pairs: optional callable (cls_a, cls_b) -> bool giving the
    preregistered expectation that the pair differs (planted arms only)."""
    servers = []
    for s, _ in raw["cells"]:
        if s not in servers:
            servers.append(s)
    classes = []
    for _, c in raw["cells"]:
        if c not in classes:
            classes.append(c)
    npair = len(classes) * (len(classes) - 1) // 2
    out = {"alpha_after_correction": ALPHA, "test": "Mann-Whitney U (normal approx, ties + continuity), Bonferroni",
           "servers": {}, "cross_server": None}
    # per-cell summaries
    cell_stats = {}
    for i, (s, c) in enumerate(raw["cells"]):
        v = sorted(_col(raw, i))
        cell_stats[f"{s}/{c}"] = {
            "n": len(v), "median_ns": st.quantile(v, 0.5), "q25_ns": st.quantile(v, 0.25),
            "q75_ns": st.quantile(v, 0.75), "q99_ns": st.quantile(v, 0.99),
            "robust_sigma_ns": (st.quantile(v, 0.75) - st.quantile(v, 0.25)) / 1.349,
            "resp_codes": {str(k): sum(1 for row in raw["resp"] if row[i] == k)
                           for k in sorted({row[i] for row in raw["resp"]})},
        }
    out["cells"] = cell_stats
    for s in servers:
        pairs = []
        for a, b in itertools.combinations(classes, 2):
            exp = expected_pairs(a, b) if expected_pairs else None
            pairs.append(_pair(raw, (s, a), (s, b), npair, exp))
        fr = _friedman_for(raw, s, classes)
        flagged = [p for p in pairs if p["flagged"]]
        out["servers"][s] = {
            "pairs": pairs, "n_pairs": npair, "n_flagged": len(flagged),
            "friedman": fr, "friedman_flagged": fr["p"] < ALPHA,
            "verdict": "distinguishable" if flagged else "not_distinguishable",
        }
        # drift check: first vs second half of the rounds, same cell (not part of the verdict)
        half = raw["n"] // 2
        drift = []
        for c in classes:
            i = raw["cells"].index([s, c])
            x = [row[i] for row in raw["times_ns"][:half] if row[i] >= 0]
            y = [row[i] for row in raw["times_ns"][half:] if row[i] >= 0]
            r = st.mann_whitney(x, y)
            drift.append({"cell": f"{s}/{c}", "median_diff_ns": r["median_diff_ns"], "p": r["p"], "log10_p": r["log10_p"]})
        out["servers"][s]["drift_first_vs_second_half"] = drift
        if primary:
            out["servers"][s]["pooled"] = pooled_test(raw, s)
            tsum = server_timing_summary(raw, s)
            if tsum:
                out["servers"][s]["server_timing"] = tsum
        if expected_pairs:
            exp_true = [p for p in pairs if p["expected_flag"]]
            exp_false = [p for p in pairs if not p["expected_flag"]]
            out["servers"][s]["expected_differ_flagged"] = f"{sum(p['flagged'] for p in exp_true)}/{len(exp_true)}"
            out["servers"][s]["expected_same_flagged"] = f"{sum(p['flagged'] for p in exp_false)}/{len(exp_false)}"
    if len(servers) >= 2:
        aa = []
        for a, b in itertools.combinations(servers, 2):
            for c in classes:
                aa.append(_pair(raw, (a, c), (b, c), len(classes)))
        flagged = [p for p in aa if p["flagged"]]
        out["cross_server"] = {"pairs": aa, "n_pairs_family": len(classes), "n_flagged": len(flagged),
                               "verdict": "distinguishable" if flagged else "not_distinguishable"}
    out["failures"] = raw["failures"]
    return out


def required_n_note():
    return ("power approximation for a pure location shift d in noise of robust sd s: "
            "z ~ (d / (2 sqrt(pi) s)) * sqrt(6 n) (Mann-Whitney, normal noise)")


def predicted_mde_ns(sigma_ns: float, n: int, n_pairs: int, power_z: float = 0.0) -> float:
    """smallest shift d with expected z >= z_crit + power_z, where z_crit is the
    two-sided Bonferroni critical value for alpha=ALPHA over n_pairs pairs."""
    zc = st.norm_isf2(ALPHA / n_pairs)
    return (zc + power_z) * 2.0 * (3.141592653589793 ** 0.5) * sigma_ns / (6.0 * n) ** 0.5


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description="RSAORC timing detector against loopback test servers")
    ap.add_argument("--server", action="append", required=True, metavar="NAME=HOST:PORT")
    ap.add_argument("--n", type=int, default=10000)
    ap.add_argument("--manifest", required=True, help="seeds.json written before the run")
    ap.add_argument("--arm", required=True)
    ap.add_argument("--class-group", default=None)
    ap.add_argument("--rep", type=int, default=0)
    ap.add_argument("--cpu", type=int, default=None)
    ap.add_argument("--out", default=None)
    ap.add_argument("--primary", action="store_true",
                    help="add the pooled delayed-vs-not Mann-Whitney (item 7 primary test) to the analysis; "
                         "meaningful only against a planted-mode server")
    ap.add_argument("--uniform-length", action="store_true",
                    help="item 8: every conformant class (valid, other_len, empty_msg) carries a 32-byte message; "
                         "non-conformant classes unchanged")
    a = ap.parse_args()
    if a.cpu is not None:
        os.sched_setaffinity(0, {a.cpu})
    man = json.load(open(a.manifest))
    srv = {}
    for item in a.server:
        name, hp = item.split("=")
        h, p = hp.rsplit(":", 1)
        srv[name] = (h, int(p))
    raw = collect(srv, a.n, man, a.arm, a.class_group or a.arm, a.rep, uniform_length=a.uniform_length)
    res = analyze(raw, primary=a.primary)
    txt = json.dumps(res, indent=1)
    if a.out:
        open(a.out, "w").write(txt)
    else:
        print(txt)
