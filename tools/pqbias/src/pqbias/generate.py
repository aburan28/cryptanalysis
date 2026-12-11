"""Drive each available library to produce keys (and ML-DSA signatures).

Every source is asked for its *default* behaviour: default keygen entry point,
default private-key export, default signing call.  Defaults are what ends up
in the field, and they are where implementations actually differ.
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from .keyformat import parse_public
from .params import PARAMS

ROOT = Path(__file__).resolve().parents[2]


def _rec(source, alg, pk, priv, msg=None, sig=None):
    r = {"source": source, "alg": alg, "pk": pk.hex(), "priv": priv.hex()}
    if sig is not None:
        r["msg"], r["sig"] = msg.hex(), sig.hex()
    return r


# ---------------------------------------------------------------- OpenSSL CLI
def find_openssl() -> dict[str, str]:
    """Map 'openssl-<version>' -> binary for every distinct OpenSSL >= 3.5 found."""
    cands = [shutil.which("openssl")] + [
        str(p) for p in sorted(Path("/opt/homebrew/opt").glob("openssl@*/bin/openssl"))
    ] + [str(p) for p in sorted(Path("/usr/local/opt").glob("openssl@*/bin/openssl"))]
    out = {}
    for c in filter(None, cands):
        try:
            v = subprocess.check_output([c, "version"], text=True).split()
            ok = subprocess.run([c, "genpkey", "-algorithm", "ML-KEM-768", "-outform", "DER"],
                                capture_output=True).returncode == 0
        except Exception:
            continue
        if v[0] == "OpenSSL" and ok:
            out.setdefault(f"openssl-{v[1]}", c)
    return out


def gen_openssl(binary: str, source: str, alg: str, n: int):
    is_dsa = PARAMS[alg].kind == "dsa"

    def one(i):
        with tempfile.TemporaryDirectory() as d:
            key, msgf = os.path.join(d, "k.der"), os.path.join(d, "m")
            priv = subprocess.check_output([binary, "genpkey", "-algorithm", alg, "-outform", "DER"])
            Path(key).write_bytes(priv)
            spki = subprocess.check_output(
                [binary, "pkey", "-inform", "DER", "-in", key, "-pubout", "-outform", "DER"])
            pk = parse_public(spki)[1]
            if not is_dsa:
                return _rec(source, alg, pk, priv)
            msg = os.urandom(32)
            Path(msgf).write_bytes(msg)
            sig = subprocess.check_output(
                [binary, "pkeyutl", "-sign", "-keyform", "DER", "-inkey", key, "-in", msgf])
            return _rec(source, alg, pk, priv, msg, sig)

    with ThreadPoolExecutor(8) as ex:
        yield from ex.map(one, range(n))


# ---------------------------------------------------------- pyca/cryptography
def gen_pyca(alg: str, n: int):
    import cryptography
    from cryptography.hazmat.primitives import serialization as s
    from cryptography.hazmat.primitives.asymmetric import mldsa, mlkem

    name = alg.replace("-", "") + "PrivateKey"
    cls = getattr(mlkem if PARAMS[alg].kind == "kem" else mldsa, name, None)
    if cls is None:
        return
    source = f"pyca-cryptography-{cryptography.__version__}"
    for _ in range(n):
        k = cls.generate()
        priv = k.private_bytes(s.Encoding.DER, s.PrivateFormat.PKCS8, s.NoEncryption())
        pk = k.public_key().public_bytes_raw()
        if PARAMS[alg].kind == "dsa":
            msg = os.urandom(32)
            yield _rec(source, alg, pk, priv, msg, k.sign(msg))
        else:
            yield _rec(source, alg, pk, priv)


# ------------------------------------------- pure-Python reference (FIPS, r3)
def gen_purepy(alg: str, n: int, round3: bool = False):
    from importlib.metadata import version

    from . import reference as ref

    inst = (ref.ROUND3 if round3 else ref.FIPS)[alg]
    lib = "dilithium-py" if PARAMS[alg].kind == "dsa" else "kyber-py"
    source = f"{lib}-{version(lib)}" + ("-round3" if round3 else "")
    for _ in range(n):
        pk, sk = inst.keygen()
        if PARAMS[alg].kind == "dsa":
            msg = os.urandom(32)
            yield _rec(source, alg, pk, sk, msg, inst.sign(sk, msg))
        else:
            yield _rec(source, alg, pk, sk)


# ------------------------------------------------------- external generators
def _external(cmd):
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0:
        return
    for line in p.stdout.splitlines():
        yield json.loads(line)


def build_external():
    """Best-effort build of the Go and Rust generators."""
    (ROOT / "build").mkdir(exist_ok=True)
    built = {}
    if shutil.which("go"):
        r = subprocess.run(["go", "build", "-o", str(ROOT / "build" / "gen-go"), "."],
                           cwd=ROOT / "generators" / "go", capture_output=True)
        if r.returncode == 0:
            built["go"] = str(ROOT / "build" / "gen-go")
    if shutil.which("cargo"):
        r = subprocess.run(["cargo", "build", "--release", "--quiet"],
                           cwd=ROOT / "generators" / "rust", capture_output=True)
        b = ROOT / "generators" / "rust" / "target" / "release" / "pqbias-gen-rust"
        if r.returncode == 0 and b.exists():
            built["rust"] = str(b)
    return built


def generate(alg: str, n: int, log=print):
    """Yield records from every source available on this machine."""
    ext = build_external()
    jobs = [(name, lambda b=b, name=name: gen_openssl(b, name, alg, n)) for name, b in find_openssl().items()]
    jobs.append(("pyca-cryptography", lambda: gen_pyca(alg, n)))
    if "go" in ext:
        jobs.append(("go-stdlib", lambda: _external([ext["go"], "-alg", alg, "-n", str(n)])))
    if "rust" in ext:
        jobs.append(("rustcrypto", lambda: _external([ext["rust"], alg, str(n)])))
    jobs.append(("pure-python FIPS", lambda: gen_purepy(alg, n)))
    jobs.append(("pure-python round-3", lambda: gen_purepy(alg, n, round3=True)))
    for name, job in jobs:
        count = 0
        for r in job():
            count += 1
            yield r
        log(f"  {name}: {count} records" + ("" if count else " (unsupported, skipped)"))
