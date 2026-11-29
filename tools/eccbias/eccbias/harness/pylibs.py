"""Generators backed by Python libraries installed in the environment.

python-cryptography   ec.generate_private_key (bundled OpenSSL, often a different version from the CLI),
                      X25519/X448/Ed25519/Ed448 generate; ECDSA via OpenSSL (random nonce).
python-ecdsa          pure Python; SigningKey.generate -> randrange(n) with os.urandom; sign_digest
                      with a random k (default) or RFC 6979 (python-ecdsa-rfc6979). s not normalised.
pycryptodome          ECC.generate; DSS 'fips-186-3' (random k) or 'deterministic-rfc6979'.
pynacl                libsodium: X25519 PrivateKey.generate (32 random bytes, unclamped as stored),
                      Ed25519 SigningKey.generate (seed).
coincurve             libsecp256k1: PrivateKey() (32 random bytes, retried until valid); signatures
                      RFC 6979 with libsecp25k1's extra entropy off, s normalised low.
"""

import hashlib

from eccbias.core.key import ECKey
from eccbias.harness import Generator, SIGN_PLAN, MESSAGES, digest

_WEIERSTRASS = ['P-224', 'P-256', 'P-384', 'P-521', 'secp256k1', 'brainpoolP256r1', 'brainpoolP384r1',
                'brainpoolP512r1']


class PythonCryptography(Generator):

    library = 'python-cryptography'

    def version(self):
        import cryptography
        from cryptography.hazmat.backends.openssl.backend import backend
        return '{} ({})'.format(cryptography.__version__, backend.openssl_version_text())

    def curves(self):
        return _WEIERSTRASS + ['X25519', 'X448', 'Ed25519', 'Ed448']

    def _curve_obj(self, curve):
        from cryptography.hazmat.primitives.asymmetric import ec
        return {'P-224': ec.SECP224R1, 'P-256': ec.SECP256R1, 'P-384': ec.SECP384R1, 'P-521': ec.SECP521R1,
                'secp256k1': ec.SECP256K1, 'brainpoolP256r1': ec.BrainpoolP256R1,
                'brainpoolP384r1': ec.BrainpoolP384R1, 'brainpoolP512r1': ec.BrainpoolP512R1}[curve]()

    def generate(self, curve, count, sign=True):
        from cryptography.hazmat.primitives import serialization, hashes
        from cryptography.hazmat.primitives.asymmetric import ec, x25519, x448, ed25519, ed448
        fmt = self.options.get('format', 'pkcs8')
        for i in range(count):
            if curve in _WEIERSTRASS:
                priv = ec.generate_private_key(self._curve_obj(curve))
            else:
                priv = {'X25519': x25519.X25519PrivateKey, 'X448': x448.X448PrivateKey,
                        'Ed25519': ed25519.Ed25519PrivateKey, 'Ed448': ed448.Ed448PrivateKey}[curve].generate()
            pf = serialization.PrivateFormat.PKCS8 if fmt == 'pkcs8' or curve not in _WEIERSTRASS \
                else serialization.PrivateFormat.TraditionalOpenSSL
            pem = priv.private_bytes(serialization.Encoding.PEM, pf, serialization.NoEncryption())
            key = ECKey.import_standard_format(pem)
            key['id'] = i
            if sign and curve in _WEIERSTRASS:
                for msg_id, _ in SIGN_PLAN:
                    sig = priv.sign(MESSAGES[msg_id], ec.ECDSA(hashes.SHA256()))
                    key.add_signature(sig, digest(msg_id), 'sha256', msg_id=msg_id)
            yield key


class PythonEcdsa(Generator):

    library = 'python-ecdsa'
    deterministic = False

    def version(self):
        import ecdsa
        return ecdsa.__version__

    def curves(self):
        from eccbias.harness.synthetic import _ecdsa_curves
        return [c for c in _WEIERSTRASS if c in _ecdsa_curves()]

    def generate(self, curve, count, sign=True):
        import ecdsa
        from ecdsa.util import sigencode_der
        from eccbias.harness.synthetic import _ecdsa_curves
        c = _ecdsa_curves()[curve]
        for i in range(count):
            sk = ecdsa.SigningKey.generate(curve=c)
            try:
                pem = sk.to_pem(format='pkcs8' if self.options.get('format', 'sec1') == 'pkcs8' else 'ssleay')
            except TypeError:  # python-ecdsa before 0.15: SEC1 only
                pem = sk.to_pem()
            key = ECKey.import_standard_format(pem)
            key['id'] = i
            if sign:
                for msg_id, _ in SIGN_PLAN:
                    dg = digest(msg_id)
                    if self.deterministic:
                        sig = sk.sign_digest_deterministic(dg, hashfunc=hashlib.sha256, sigencode=sigencode_der)
                    else:
                        sig = sk.sign_digest(dg, sigencode=sigencode_der)
                    key.add_signature(sig, dg, 'sha256', msg_id=msg_id)
            yield key


class PythonEcdsaDeterministic(PythonEcdsa):
    deterministic = True


class PyCryptodome(Generator):

    library = 'pycryptodome'
    mode = 'fips-186-3'

    def version(self):
        import Crypto
        return Crypto.__version__

    def curves(self):
        return ['P-224', 'P-256', 'P-384', 'P-521', 'Ed25519', 'Ed448']

    def generate(self, curve, count, sign=True):
        from Crypto.PublicKey import ECC
        from Crypto.Signature import DSS
        from Crypto.Hash import SHA256
        name = {'P-224': 'p224', 'P-256': 'p256', 'P-384': 'p384', 'P-521': 'p521',
                'Ed25519': 'ed25519', 'Ed448': 'ed448'}[curve]
        for i in range(count):
            k = ECC.generate(curve=name)
            pem = k.export_key(format='PEM')
            key = ECKey.import_standard_format(pem)
            key['id'] = i
            if sign and curve.startswith('P-'):
                signer = DSS.new(k, self.mode, encoding='der')
                for msg_id, _ in SIGN_PLAN:
                    sig = signer.sign(SHA256.new(MESSAGES[msg_id]))
                    key.add_signature(sig, digest(msg_id), 'sha256', msg_id=msg_id)
            yield key


class PyCryptodomeDeterministic(PyCryptodome):
    mode = 'deterministic-rfc6979'


class PyNaCl(Generator):

    library = 'libsodium (PyNaCl)'

    def version(self):
        import nacl
        try:
            from nacl._sodium import ffi, lib
            sodium = ffi.string(lib.sodium_version_string()).decode()
        except Exception:
            sodium = '?'
        return '{} (libsodium {})'.format(nacl.__version__, sodium)

    def curves(self):
        return ['X25519', 'Ed25519']

    def generate(self, curve, count, sign=True):
        import nacl.public
        import nacl.signing
        for i in range(count):
            if curve == 'X25519':
                priv = nacl.public.PrivateKey.generate()
                raw, pub = bytes(priv), bytes(priv.public_key)
            else:
                sk = nacl.signing.SigningKey.generate()
                raw, pub = bytes(sk), bytes(sk.verify_key)
            yield ECKey(curve=curve, d=int.from_bytes(raw, 'little'), pub=pub, id=i,
                        enc={'container': 'raw', 'priv_len': len(raw)})


class Coincurve(Generator):

    library = 'libsecp256k1 (coincurve)'

    def version(self):
        import coincurve
        try:
            return coincurve.__version__
        except AttributeError:  # old coincurve has no __version__
            from importlib.metadata import version
            return version('coincurve')

    def curves(self):
        return ['secp256k1']

    def generate(self, curve, count, sign=True):
        import coincurve
        for i in range(count):
            priv = coincurve.PrivateKey()
            pub = priv.public_key.format(compressed=False)
            key = ECKey(curve='secp256k1', d=priv.to_int(), x=int.from_bytes(pub[1:33], 'big'),
                        y=int.from_bytes(pub[33:], 'big'), id=i,
                        enc={'container': 'raw', 'priv_len': 32, 'point_prefix': 4})
            if sign:
                for msg_id, _ in SIGN_PLAN:
                    sig = priv.sign(MESSAGES[msg_id], hasher=lambda m: hashlib.sha256(m).digest())
                    key.add_signature(sig, digest(msg_id), 'sha256', msg_id=msg_id)
            yield key
