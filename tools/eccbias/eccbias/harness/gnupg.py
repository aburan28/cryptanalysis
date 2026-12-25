"""GnuPG / libgcrypt generator.

`gpg --quick-generate-key` in a throw-away home directory makes a primary key on nistp256/nistp384/
nistp521/brainpool*/secp256k1 (ECDSA), ed25519 (EdDSA) or cv25519 (ECDH, as an encryption subkey of
an ed25519 primary). The unprotected secret key is exported and the OpenPGP packets are parsed here
(RFC 4880 / 9580 secret-key packet v4: algorithm, curve OID, public MPI, S2K usage 0, secret MPI).
Signatures: `gpg --detach-sign` over the harness messages; the ECDSA r,s MPIs are read from the
signature packet. libgcrypt generates ECDSA nonces with RFC 6979 since 1.6 (so repeated signatures
of the same message are identical only if the signature packet's hashed metadata is identical, which
includes the creation time; the harness fixes `--faked-system-time` for that).

This generator is slow (a gpg process per key) and off by default in `eccbias gen --all`.
"""

import os
import shutil
import subprocess
import tempfile

from eccbias.core import der
from eccbias.core.key import ECKey
from eccbias.harness import Generator, SIGN_PLAN, MESSAGES, digest

_ALGO = {'P-256': 'nistp256', 'P-384': 'nistp384', 'P-521': 'nistp521', 'brainpoolP256r1': 'brainpoolP256r1',
         'brainpoolP384r1': 'brainpoolP384r1', 'brainpoolP512r1': 'brainpoolP512r1', 'secp256k1': 'secp256k1',
         'Ed25519': 'ed25519', 'X25519': 'cv25519'}


def _read_mpi(data, pos):
    bits = int.from_bytes(data[pos:pos + 2], 'big')
    nbytes = (bits + 7) // 8
    return int.from_bytes(data[pos + 2:pos + 2 + nbytes], 'big'), pos + 2 + nbytes, nbytes


def iter_packets(data):
    pos = 0
    while pos < len(data):
        tag_byte = data[pos]
        if not tag_byte & 0x80:
            raise ValueError('Not an OpenPGP packet')
        if tag_byte & 0x40:
            tag = tag_byte & 0x3F
            first = data[pos + 1]
            if first < 192:
                length, hlen = first, 2
            elif first < 224:
                length, hlen = ((first - 192) << 8) + data[pos + 2] + 192, 3
            elif first == 255:
                length, hlen = int.from_bytes(data[pos + 2:pos + 6], 'big'), 6
            else:
                raise ValueError('Partial body lengths not supported')
        else:
            tag = (tag_byte >> 2) & 0x0F
            ltype = tag_byte & 3
            if ltype == 3:
                raise ValueError('Indeterminate length not supported')
            hlen = 1 + (1 << ltype)
            length = int.from_bytes(data[pos + 1:pos + hlen], 'big')
        yield tag, data[pos + hlen:pos + hlen + length]
        pos += hlen + length


def parse_secret_key_packet(body):
    """Return dict(algo, oid, pub, d, d_len, kdf) for a v4 secret-key packet without protection."""
    if body[0] != 4:
        raise ValueError('Only v4 keys are parsed')
    algo = body[5]
    pos = 6
    oid_len = body[pos]
    oid = der.oid_to_str(body[pos + 1:pos + 1 + oid_len])
    pos += 1 + oid_len
    pub, pos, _ = _read_mpi(body, pos)
    if algo == 18:  # ECDH: KDF parameters
        klen = body[pos]
        pos += 1 + klen
    if body[pos] != 0:
        raise ValueError('Secret key is protected')
    pos += 1
    d, pos, d_len = _read_mpi(body, pos)
    return {'algo': algo, 'oid': oid, 'pub': pub, 'd': d, 'd_len': d_len}


def parse_signature_packet(body):
    if body[0] != 4:
        raise ValueError('Only v4 signatures are parsed')
    hashed_len = int.from_bytes(body[4:6], 'big')
    pos = 6 + hashed_len
    unhashed_len = int.from_bytes(body[pos:pos + 2], 'big')
    pos += 2 + unhashed_len + 2  # hash left bits
    r, pos, r_len = _read_mpi(body, pos)
    s, pos, s_len = _read_mpi(body, pos)
    return {'r': r, 's': s, 'r_len': r_len, 's_len': s_len, 'hashed_len': hashed_len}


class GnuPG(Generator):

    library = 'GnuPG (libgcrypt)'

    def __init__(self, name, **options):
        super().__init__(name, **options)
        self.binary = options.get('binary', shutil.which('gpg') or 'gpg')

    def version(self):
        out = subprocess.run([self.binary, '--version'], check=True, capture_output=True, text=True).stdout
        lines = out.splitlines()
        gcrypt = [l for l in lines if l.startswith('libgcrypt')]
        return '{} {}'.format(lines[0].split()[-1], gcrypt[0].replace('libgcrypt ', 'libgcrypt-') if gcrypt else '')

    def curves(self):
        return list(_ALGO)

    def _gpg(self, home, *args, input=None):
        # gpg >= 2.2 runs on a frozen faked clock ('!') so key metadata is fixed. gpg 2.1 runs on the real clock: an
        # advancing faked clock restarts at the same second in every invocation, so a key created a second "later"
        # can be refused at signing as created in the future (seen as exit status 2 from --detach-sign on Debian 9).
        # --ignore-time-conflict is the backstop. Timestamps are metadata; the scalar comes from libgcrypt.
        clock = ['--faked-system-time', '1700000000!'] if self._version_tuple() >= (2, 2) else ['--ignore-time-conflict']
        cmd = [self.binary, '--homedir', home, '--batch', '--yes', '--pinentry-mode', 'loopback', '--passphrase', '',
               '--no-tty', '--quiet'] + clock + list(args)
        # Output goes through files, not pipes, so that a daemonized gpg-agent holding an inherited pipe can never
        # block the read. This was suspected when gpg 2.1 cells went silent on Debian 9 pods, but a diagnostic pod
        # showed no hang: gpg 2.1.18 just takes about 1 s per key (200 keys in 209 s).
        with tempfile.TemporaryFile() as out, tempfile.TemporaryFile() as err:
            proc = subprocess.run(cmd, stdout=out, stderr=err, input=input, timeout=300)
            out.seek(0)
            if proc.returncode != 0:
                err.seek(0)
                stderr = err.read()
                raise RuntimeError('gpg exit {} for {}: {}'.format(proc.returncode, ' '.join(args[:1]) or 'gpg',
                                                                    stderr.decode(errors='replace').strip()[-500:]))
            return out.read()

    def _kill_agent(self, home):
        gpgconf = os.path.join(os.path.dirname(self.binary), 'gpgconf')
        try:
            subprocess.run([gpgconf if os.path.exists(gpgconf) else 'gpgconf', '--homedir', home, '--kill',
                            'gpg-agent'], stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                           stderr=subprocess.DEVNULL, timeout=30)
        except (OSError, subprocess.TimeoutExpired):
            pass

    def _version_tuple(self):
        if not hasattr(self, '_vt'):
            out = subprocess.run([self.binary, '--version'], check=True, capture_output=True, text=True).stdout
            ver = out.splitlines()[0].split()[-1]
            self._vt = tuple(int(''.join(c for c in x if c.isdigit()) or 0) for x in ver.split('.')[:2])
        return self._vt

    def generate(self, curve, count, sign=True):
        algo = _ALGO[curve]
        for i in range(count):
            with tempfile.TemporaryDirectory(prefix='eccbias-gpg-') as home:
                os.chmod(home, 0o700)
                uid = 'eccbias-{}@example.invalid'.format(i)
                if curve == 'X25519':
                    self._gpg(home, '--quick-generate-key', uid, 'ed25519', 'sign', 'never')
                    self._gpg(home, '--quick-add-key', self._fingerprint(home), 'cv25519', 'encr', 'never')
                else:
                    self._gpg(home, '--quick-generate-key', uid, algo, 'sign', 'never')
                exported = self._gpg(home, '--export-secret-keys')
                packets = list(iter_packets(exported))
                want_tag = 7 if curve == 'X25519' else 5  # secret subkey vs secret key
                sk = next(parse_secret_key_packet(b) for t, b in packets if t == want_tag)
                key = ECKey(curve=curve, id=i, enc={'container': 'openpgp', 'priv_len': sk['d_len'],
                                                    'oid': sk['oid']})
                if curve in ('X25519', 'Ed25519'):
                    # OpenPGP stores the Curve25519 secret as an MPI whose big-endian bytes are the raw
                    # little-endian scalar reversed (checked against the public key in the tests), so the MPI
                    # integer already equals the raw bytes read little-endian, like the other libraries' d.
                    # The EdDSA secret is the 32-byte seed as a big-endian MPI, so reverse it for our
                    # little-endian convention. Both cases are checked by verify_key (d*G == Q) in `gen`.
                    key['d'] = sk['d'] if curve == 'X25519' else int.from_bytes(sk['d'].to_bytes(32, 'big'), 'little')
                    key['pub'] = sk['pub'].to_bytes((sk['pub'].bit_length() + 7) // 8, 'big')
                else:
                    key['d'] = sk['d']
                    pub = sk['pub'].to_bytes((sk['pub'].bit_length() + 7) // 8, 'big')
                    half = (len(pub) - 1) // 2
                    key['x'] = int.from_bytes(pub[1:1 + half], 'big')
                    key['y'] = int.from_bytes(pub[1 + half:], 'big')
                    key['enc']['point_prefix'] = pub[0]
                    if sign:
                        for msg_id, _ in SIGN_PLAN:
                            sig = self._gpg(home, '--detach-sign', '--digest-algo', 'SHA256', input=MESSAGES[msg_id])
                            info = next(parse_signature_packet(b) for t, b in iter_packets(sig) if t == 2)
                            # OpenPGP hashes message || signature metadata; the z used is not sha256(msg), so the
                            # nonce cannot be recovered from our digest. Record r, s and lengths only.
                            key.setdefault('sigs', []).append({'r': info['r'], 's': info['s'],
                                                               'r_len': info['r_len'], 's_len': info['s_len'],
                                                               'format': 'openpgp', 'msg_id': msg_id,
                                                               'hash': 'sha256'})
                self._kill_agent(home)  # one agent per throw-away home; do not leave thousands running
                yield key

    def _fingerprint(self, home):
        out = self._gpg(home, '--list-secret-keys', '--with-colons').decode()
        for line in out.splitlines():
            if line.startswith('fpr:'):
                return line.split(':')[9]
        raise RuntimeError('No fingerprint found')
