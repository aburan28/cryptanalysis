"""Generators that drive a small native program per implementation (the Go driver's pattern).

Every program prints one JSON record per key in the eccbias program format:

    {"d": hex, "x": hex, "y": hex, "pub": hex, "sec1": hex, "pkcs8": hex, "sigs": [DER hex, ...]}

Weierstrass d, x, y are big-endian integers; X25519/Ed25519 d and pub are the raw stored bytes (read as
little-endian, like every other eccbias driver). Signatures are over the harness messages (SIGN_PLAN).
Programs live in eccbias/harness/programs/ and are built once per version into ~/.cache/eccbias.

  java-sunec   JDK java.security (SunEC): KeyPairGenerator, Signature SHA256withECDSA (random k)
  java-bc      Bouncy Castle lightweight API: ECKeyPairGenerator, ECDSASigner (random k), X/Ed25519 params
  rust-crypto  RustCrypto p256 / k256 (RFC 6979 signing; k256 normalises low-s), dalek ed25519 / x25519
  mbedtls      Mbed TLS 2.28/3.x: mbedtls_ecp_gen_key, mbedtls_ecdsa_sign (random k)
  wolfssl      wolfCrypt: wc_ecc_make_key_ex, wc_ecc_sign_hash (random k), wc_curve25519_make_key
"""

import glob
import hashlib
import json
import os
import shutil
import subprocess

from eccbias.core import der
from eccbias.core.key import ECKey
from eccbias.harness import Generator, SIGN_PLAN, MESSAGES, digest

HERE = os.path.join(os.path.dirname(__file__), 'programs')
CACHE = os.environ.get('ECCBIAS_CACHE', os.path.join(os.path.expanduser('~'), '.cache', 'eccbias'))


def parse_records(curve, lines, sign=True):
    """Turn program-format JSON lines into ECKeys (shared by the Go and the program drivers)."""
    for i, line in enumerate(lines):
        line = line.strip()
        if not line or not line.startswith('{'):
            continue
        r = json.loads(line)
        key = ECKey(curve=curve, id=i)
        pkcs8 = bytes.fromhex(r['pkcs8']) if r.get('pkcs8') else None
        if curve in ('X25519', 'Ed25519', 'X448', 'Ed448'):
            key['d'] = int.from_bytes(bytes.fromhex(r['d']), 'little')
            key['pub'] = bytes.fromhex(r['pub'])
            if pkcs8:
                key['enc'] = der.describe_private_key(pkcs8)
            else:
                key['enc'] = {'container': 'raw', 'priv_len': len(r['d']) // 2}
        else:
            key['d'] = int(r['d'], 16)
            key['x'] = int(r['x'], 16)
            key['y'] = int(r['y'], 16)
            if r.get('sec1'):
                enc = der.describe_private_key(bytes.fromhex(r['sec1']))
                enc['pkcs8'] = der.describe_private_key(pkcs8) if pkcs8 else None
            elif pkcs8:
                enc = der.describe_private_key(pkcs8)
            else:
                # d arrives as a hex integer (Java's BigInteger.toString(16) drops leading zeros), so its length
                # says nothing about how the library stores the scalar: no priv_len for this container
                enc = {'container': 'raw', 'priv_len': None, 'point_prefix': 4}
            key['enc'] = enc
            if sign:
                for (msg_id, _), sig in zip(SIGN_PLAN, r.get('sigs', [])):
                    key.add_signature(bytes.fromhex(sig), digest(msg_id), 'sha256', msg_id=msg_id)
        yield key


def _messages(sign):
    return [MESSAGES[m].hex() for m, _ in SIGN_PLAN] if sign else []


def _run(cmd, what, env=None):
    proc = subprocess.run(cmd, capture_output=True, text=True, env=env)
    if proc.returncode != 0:
        raise RuntimeError('{} failed: {}'.format(what, proc.stderr.strip()[-2000:]))
    return proc.stdout


def _source_hash(*paths):
    h = hashlib.sha256()
    for p in paths:
        with open(p, 'rb') as f:
            h.update(f.read())
    return h.hexdigest()[:12]


class ProgramGenerator(Generator):
    category = 'Library'

    def generate(self, curve, count, sign=True):
        # run in chunks so one process does not hold a whole shard's records in memory
        out = _run(self.command(curve, count, _messages(sign)), self.library)
        yield from parse_records(curve, out.splitlines(), sign)


# ---------------------------------------------------------------------------- JVM

class _Java(ProgramGenerator):
    mode = None

    def __init__(self, name, **options):
        super().__init__(name, **options)
        self.java = options.get('java', shutil.which('java') or 'java')
        self.classpath = options.get('classpath') or os.environ.get('ECCBIAS_BCPROV') or self._find_bcprov()

    @staticmethod
    def _find_bcprov():
        for pattern in ('/usr/share/java/bcprov.jar', '/usr/share/java/bcprov*.jar',
                        os.path.join(CACHE, 'bcprov*.jar')):
            hits = sorted(glob.glob(pattern))
            if hits:
                return hits[-1]
        return None

    def _base(self):
        cmd = [self.java]
        if self.classpath:
            cmd += ['-cp', self.classpath]
        return cmd + [os.path.join(HERE, 'EccbiasGen.java')]

    def _versions(self):
        out = _run(self._base() + ['version', 'x', '0'], 'java version').split()
        return out[0], (out[1] if len(out) > 1 else 'none')

    def command(self, curve, count, msgs):
        return self._base() + [self.mode, curve, str(count)] + msgs


class JavaSunEC(_Java):
    library = 'Java SunEC'
    mode = 'sunec'

    def version(self):
        return self._versions()[0]

    def curves(self):
        major = int(self.version().split('.')[0])
        out = ['P-256', 'P-384', 'P-521']
        if major < 16:
            out.append('secp256k1')        # removed from SunEC in JDK 16
        if major >= 11:
            out.append('X25519')
        if major >= 15:
            out.append('Ed25519')
        return out


class JavaBC(_Java):
    library = 'Bouncy Castle'
    mode = 'bc'

    def version(self):
        java, bc = self._versions()
        if bc == 'none':
            raise RuntimeError('bcprov jar not found (ECCBIAS_BCPROV or classpath=)')
        return '{} (Java {})'.format(bc, java)

    def curves(self):
        return ['P-256', 'P-384', 'secp256k1', 'X25519', 'Ed25519']


# ---------------------------------------------------------------------------- Rust

class RustCrypto(ProgramGenerator):
    library = 'RustCrypto'

    def __init__(self, name, **options):
        super().__init__(name, **options)
        self.cargo = options.get('cargo', shutil.which('cargo') or os.path.expanduser('~/.cargo/bin/cargo'))

    def binary(self):
        src = os.path.join(HERE, 'rust')
        tag = _source_hash(os.path.join(src, 'Cargo.toml'), os.path.join(src, 'src', 'main.rs'))
        build = os.path.join(CACHE, 'rust-' + tag)
        exe = os.path.join(build, 'target', 'release', 'eccbias-gen')
        if not os.path.exists(exe):
            if os.path.exists(build):
                shutil.rmtree(build)
            shutil.copytree(src, build, ignore=shutil.ignore_patterns('target'))
            _run([self.cargo, 'build', '--release', '--quiet', '--manifest-path', os.path.join(build, 'Cargo.toml')],
                 'cargo build')
        return exe

    def version(self):
        return _run([self.binary(), 'version'], 'rust version').strip()

    def curves(self):
        return ['P-256', 'secp256k1', 'X25519', 'Ed25519']

    def command(self, curve, count, msgs):
        return [self.binary(), curve, str(count)] + msgs


# ---------------------------------------------------------------------------- C libraries

class _CProgram(ProgramGenerator):
    program = None   # C source file in programs/ (not `source`: that is Generator.source(curve))
    libs = ()

    def __init__(self, name, **options):
        super().__init__(name, **options)
        self.cc = options.get('cc', shutil.which('cc') or 'cc')
        self.cflags = options.get('cflags', '').split()

    def binary(self):
        src = os.path.join(HERE, self.program)
        tag = _source_hash(src) + '-' + hashlib.sha256(' '.join(self.cflags).encode()).hexdigest()[:6]
        exe = os.path.join(CACHE, '{}-{}'.format(os.path.splitext(self.program)[0], tag))
        if not os.path.exists(exe):
            os.makedirs(CACHE, exist_ok=True)
            _run([self.cc, '-O2', '-o', exe, src] + self.cflags + list(self.libs), 'cc ' + self.program)
        return exe

    def version(self):
        return _run([self.binary(), 'version'], self.library + ' version').strip()

    def command(self, curve, count, msgs):
        return [self.binary(), curve, str(count)] + msgs


class MbedTLS(_CProgram):
    library = 'Mbed TLS'
    program = 'mbedtls_gen.c'
    libs = ('-lmbedtls', '-lmbedx509', '-lmbedcrypto')

    def curves(self):
        return ['P-256', 'P-384', 'secp256k1', 'X25519']


class WolfSSL(_CProgram):
    library = 'wolfSSL'
    program = 'wolfssl_gen.c'
    libs = ('-lwolfssl',)

    def curves(self):
        return ['P-256', 'P-384', 'secp256k1', 'X25519']


class BoringSSL(_CProgram):
    """BoringSSL built from source: option `prefix` or ECCBIAS_BORINGSSL (default /opt/boringssl) holds
    include/, lib/libcrypto.a and a TAG file naming the release tag it was built from."""
    library = 'BoringSSL'
    program = 'boringssl_gen.c'

    def __init__(self, name, **options):
        super().__init__(name, **options)
        self.prefix = options.get('prefix') or os.environ.get('ECCBIAS_BORINGSSL', '/opt/boringssl')
        tag_file = os.path.join(self.prefix, 'TAG')
        tag = open(tag_file).read().strip() if os.path.exists(tag_file) else 'unknown'
        self.cflags = self.cflags + ['-DBSSL_TAG="{}"'.format(tag), '-I' + os.path.join(self.prefix, 'include')]
        self.libs = (os.path.join(self.prefix, 'lib', 'libcrypto.a'), '-lstdc++', '-lpthread')

    def curves(self):
        return ['P-224', 'P-256', 'P-384', 'P-521', 'X25519', 'Ed25519']

