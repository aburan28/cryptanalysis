#!/usr/bin/env python3
"""RSAORC loopback decryption oracle for the timing detector.

SCOPE: binds 127.0.0.1 only, uses a THROWAWAY 2048-bit RSA key derived from a
frozen seed with a non-cryptographic PRNG (random.Random).  The key is
reproducible by anyone who knows the seed and has no value.  It is never
written to disk or printed; only SHA-256(N) is printed.  Do not point real keys
at this program.

Modes
  leaky    raw RSA private operation, then PKCS#1 v1.5 unpadding written with an
           early return on every check.  Distinct one-byte responses: 0x01 ok,
           0x02 bad padding, 0x03 short message (empty message after the
           separator).  Positive control (H2-style) and the oracle for a later
           Bleichenbacher driver (H1, not built here).
  planted  raw RSA private operation, then a branch-free (constant-shape)
           validity computation and one constant response byte.  Every request
           calls spin_us(delay * (1 - valid)): the same calls on both paths, a
           busy-wait of --delay-us microseconds only when the padding is
           invalid and 0 otherwise.  --delay-us 0 is therefore the no-planted-
           delay control with identical code on both paths.  (Before the
           2026-11-29 repair the spin ran only on the invalid path, so D = 0
           still leaked about 1.6 us.)  Positive control for the sensitivity
           curve (H3).
  correct  cryptography library PKCS1v15 decrypt (OpenSSL), any exception
           swallowed, one constant response byte.  Negative control.  The
           library's decrypt applies implicit rejection when the linked OpenSSL
           supports it; the READY line records what was observed.

Protocol (one persistent connection, requests handled in order)
  b'P'            -> 2 bytes length (big endian) + modulus N, big endian
  b'C' + 256 B    -> 1 response byte
  b'T'            -> 4 bytes count + count x (u32 handler_ns, u32 spin_ns), little endian: the server-side
                     per-request handler times recorded since the last 'T' (only with --handler-timing, planted
                     mode; count 0 otherwise); the log is then cleared.  handler_ns = perf_counter_ns from the
                     moment the 257-byte request is fully received to just before the response is sent
                     (decrypt + validity + spin); spin_ns = the spin_us call alone.  (item 7, 2026-11-29)
  b'X'            -> server exits
"""
from __future__ import annotations

import argparse
import ctypes
import gc
import hashlib
import json
import math
import os
import random
import socket
import sys
import time
from array import array

E = 65537
K = 256  # modulus bytes


# --------------------------------------------------------------------------
# seeded throwaway key generation
# --------------------------------------------------------------------------
_SMALL_PRIMES = [p for p in range(3, 3000, 2) if all(p % q for q in range(3, int(p ** 0.5) + 1, 2))]


def _is_probable_prime(n: int, rng: random.Random, rounds: int = 32) -> bool:
    if n < 2:
        return False
    for p in _SMALL_PRIMES:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for _ in range(rounds):
        a = rng.randrange(2, n - 2)
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _gen_prime(bits: int, rng: random.Random) -> int:
    while True:
        c = rng.getrandbits(bits) | (3 << (bits - 2)) | 1
        if math.gcd(E, c - 1) != 1:
            continue
        if _is_probable_prime(c, rng):
            return c


def gen_key_numbers(seed: int):
    """Return (p, q, d, N) for a 2048-bit key derived from seed."""
    rng = random.Random(seed)
    p = _gen_prime(1024, rng)
    q = _gen_prime(1024, rng)
    while q == p:
        q = _gen_prime(1024, rng)
    n = p * q
    assert n.bit_length() == 2048
    d = pow(E, -1, math.lcm(p - 1, q - 1))
    return p, q, d, n


# --------------------------------------------------------------------------
# raw RSA private operation through the system libcrypto (fast), with a
# pure-Python CRT fallback
# --------------------------------------------------------------------------
class RawRSA:
    def __init__(self, p, q, d, n, der: bytes):
        self.p, self.q, self.n = p, q, n
        self.dp, self.dq, self.iq = d % (p - 1), d % (q - 1), pow(q, -1, p)
        self.backend = "python-crt"
        self._lib = None
        try:
            lib = ctypes.CDLL("libcrypto.so.3")
            lib.d2i_RSAPrivateKey.restype = ctypes.c_void_p
            lib.d2i_RSAPrivateKey.argtypes = [ctypes.c_void_p, ctypes.POINTER(ctypes.c_char_p), ctypes.c_long]
            lib.RSA_private_decrypt.argtypes = [ctypes.c_int, ctypes.c_char_p, ctypes.c_char_p, ctypes.c_void_p, ctypes.c_int]
            lib.RSA_private_decrypt.restype = ctypes.c_int
            self._der = ctypes.c_char_p(der)  # keep alive
            ptr = ctypes.c_char_p(der)
            self._rsa = lib.d2i_RSAPrivateKey(None, ctypes.byref(ptr), len(der))
            if self._rsa:
                self._lib = lib
                self._out = ctypes.create_string_buffer(K)
                self.backend = "libcrypto.so.3 RSA_private_decrypt(RSA_NO_PADDING)"
        except OSError:
            pass

    def decrypt_raw(self, ct: bytes) -> bytes:
        if self._lib is not None:
            r = self._lib.RSA_private_decrypt(K, ct, self._out, self._rsa, 3)
            if r == K:
                return self._out.raw
        c = int.from_bytes(ct, "big")
        mp = pow(c % self.p, self.dp, self.p)
        mq = pow(c % self.q, self.dq, self.q)
        h = (self.iq * (mp - mq)) % self.p
        return (mq + h * self.q).to_bytes(K, "big")


# --------------------------------------------------------------------------
# unpadding variants
# --------------------------------------------------------------------------
OK, BAD_PADDING, SHORT_MESSAGE = 1, 2, 3


def leaky_unpad(em: bytes) -> int:
    """PKCS#1 v1.5 (type 2) unpadding with deliberate early returns."""
    if em[0] != 0x00:
        return BAD_PADDING
    if em[1] != 0x02:
        return BAD_PADDING
    sep = -1
    for i in range(2, K):  # data-dependent loop length
        if em[i] == 0x00:
            sep = i
            break
    if sep < 0:
        return BAD_PADDING
    if sep < 10:  # fewer than 8 padding bytes
        return BAD_PADDING
    if sep == K - 1:  # nothing after the separator
        return SHORT_MESSAGE
    return OK


def constant_shape_valid(em: bytes) -> int:
    """1 if em is a conformant type-2 block, else 0, with no data-dependent
    branch or loop bound (constant shape at the Python level; Python itself is
    not constant time at the machine level)."""
    looking = 1
    sep = 0
    for i in range(2, K):
        is_zero = ((em[i] - 1) >> 8) & 1  # 1 iff em[i] == 0
        hit = looking & is_zero
        sep += hit * i
        looking &= 1 - is_zero
    found = 1 - looking
    header = 1 ^ ((em[0] | (em[1] ^ 2)) != 0)
    long_ps = 1 ^ (sep < 10)
    return header & found & long_ps


def spin_us(us: int) -> None:
    end = time.perf_counter_ns() + us * 1000
    while time.perf_counter_ns() < end:
        pass


# --------------------------------------------------------------------------
# server
# --------------------------------------------------------------------------
def recv_exact(conn: socket.socket, buf: bytearray, n: int) -> bool:
    view = memoryview(buf)
    got = 0
    while got < n:
        r = conn.recv_into(view[got:n], n - got)
        if r == 0:
            return False
        got += r
    return True


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--mode", choices=("leaky", "planted", "correct"), required=True)
    ap.add_argument("--port", type=int, default=0, help="0 = ephemeral")
    ap.add_argument("--delay-us", type=int, default=0, help="planted mode: delay on the bad-padding path")
    ap.add_argument("--key-seed", type=int, required=True, help="seed for the throwaway key (frozen in seeds.json)")
    ap.add_argument("--cpu", type=int, default=None, help="pin this process to one CPU if allowed")
    ap.add_argument("--handler-timing", action="store_true",
                    help="planted mode: record server-side handler and spin time per request (fetch with op 'T')")
    args = ap.parse_args()

    if args.cpu is not None:
        try:
            os.sched_setaffinity(0, {args.cpu})
        except (AttributeError, OSError) as exc:
            print(f"# affinity not applied: {exc}", file=sys.stderr)

    p, q, d, n = gen_key_numbers(args.key_seed)
    from cryptography.hazmat.primitives import serialization
    from cryptography.hazmat.primitives.asymmetric import padding, rsa

    priv = rsa.RSAPrivateNumbers(
        p, q, d, d % (p - 1), d % (q - 1), pow(q, -1, p), rsa.RSAPublicNumbers(E, n)
    ).private_key()
    der = priv.private_bytes(serialization.Encoding.DER, serialization.PrivateFormat.TraditionalOpenSSL,
                             serialization.NoEncryption())
    raw = RawRSA(p, q, d, n, der)
    n_bytes = n.to_bytes(K, "big")
    del d  # keep only what the modes need

    info = {"mode": args.mode, "delay_us": args.delay_us if args.mode == "planted" else 0,
            "n_sha256": hashlib.sha256(n_bytes).hexdigest(), "key_seed": args.key_seed,
            "key_generation": "random.Random(seed) Miller-Rabin, throwaway, reproducible, not secret",
            "pid": os.getpid(), "cpu_affinity": sorted(os.sched_getaffinity(0)),
            "raw_backend": raw.backend if args.mode != "correct" else None,
            "handler_timing": bool(args.handler_timing and args.mode == "planted")}
    if args.mode == "correct":
        try:
            from cryptography.hazmat.backends.openssl.backend import backend
            info["openssl"] = backend.openssl_version_text()
        except Exception:  # pragma: no cover
            info["openssl"] = "unknown"
        # probe: does a bad-padding block raise, or is it implicitly rejected?
        probe = os.urandom(K - 1)
        probe_ct = pow(int.from_bytes(b"\x01" + probe[:K - 1], "big") % n, E, n).to_bytes(K, "big")
        try:
            priv.decrypt(probe_ct, padding.PKCS1v15())
            info["bad_padding_probe"] = "returned plaintext (implicit rejection)"
        except Exception as exc:
            info["bad_padding_probe"] = f"raised {type(exc).__name__}"

    srv = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
    srv.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
    srv.bind(("127.0.0.1", args.port))  # loopback only, by construction
    srv.listen(1)
    info["port"] = srv.getsockname()[1]
    print("READY " + json.dumps(info), flush=True)

    mode, delay = args.mode, args.delay_us
    htime = bool(args.handler_timing and mode == "planted")
    hlog, slog = array("I"), array("I")
    pc = time.perf_counter_ns
    gc.collect()
    gc.freeze()
    gc.disable()
    buf = bytearray(1 + K)
    r_ok, r_bad, r_short, r_const = b"\x01", b"\x02", b"\x03", b"\x00"
    pkcs1 = padding.PKCS1v15()
    while True:
        conn, _ = srv.accept()
        conn.setsockopt(socket.IPPROTO_TCP, socket.TCP_NODELAY, 1)
        try:
            while recv_exact(conn, buf, 1):
                op = buf[0]
                if op == 0x43:  # 'C'
                    if not recv_exact(conn, buf, K):
                        break
                    ct = bytes(buf[:K])
                    if mode == "leaky":
                        code = leaky_unpad(raw.decrypt_raw(ct))
                        conn.sendall(r_ok if code == OK else (r_bad if code == BAD_PADDING else r_short))
                    elif mode == "planted":
                        # identical calls on both paths (repair, 2026-11-29): the delay argument is the
                        # only thing that differs, so --delay-us 0 has no timing asymmetry by construction
                        if htime:
                            t0 = pc()
                            valid = constant_shape_valid(raw.decrypt_raw(ct))
                            t1 = pc()
                            spin_us(delay * (1 - valid))
                            t2 = pc()
                            hlog.append(t2 - t0)
                            slog.append(t2 - t1)
                        else:
                            valid = constant_shape_valid(raw.decrypt_raw(ct))
                            spin_us(delay * (1 - valid))
                        conn.sendall(r_const)
                    else:
                        try:
                            priv.decrypt(ct, pkcs1)
                        except Exception:
                            pass
                        conn.sendall(r_const)
                elif op == 0x50:  # 'P'
                    conn.sendall(len(n_bytes).to_bytes(2, "big") + n_bytes)
                elif op == 0x54:  # 'T'
                    cnt = len(hlog)
                    body = bytearray(4 + 8 * cnt)
                    body[:4] = cnt.to_bytes(4, "little")
                    for j in range(cnt):
                        body[4 + 8 * j:8 + 8 * j] = hlog[j].to_bytes(4, "little")
                        body[8 + 8 * j:12 + 8 * j] = slog[j].to_bytes(4, "little")
                    del hlog[:], slog[:]
                    conn.sendall(bytes(body))
                elif op == 0x58:  # 'X'
                    conn.close()
                    srv.close()
                    return 0
                else:
                    break
        except (ConnectionError, OSError):
            pass
        finally:
            conn.close()


if __name__ == "__main__":
    sys.exit(main())
