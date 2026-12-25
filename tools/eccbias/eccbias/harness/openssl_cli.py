"""OpenSSL command-line generators.

openssl-genpkey: `openssl genpkey -algorithm EC -pkeyopt ec_paramgen_curve:<curve>` (PKCS#8 output);
                 X25519/X448/Ed25519/Ed448 via `-algorithm <name>`.
openssl-ecparam: `openssl ecparam -genkey -name <curve> -noout` (legacy SEC1 ECPrivateKey output).
Both run the same key generation (EC_KEY_generate_key -> BN_priv_rand_range, rejection sampling), so
their scalar distributions are an A/A pair; only the encoding features differ. Signatures:
`openssl pkeyutl -sign -rawin -digest sha256` (random nonce; OpenSSL has no RFC 6979 mode).
"""

import os
import shutil
import subprocess
import tempfile

from eccbias.core.key import ECKey
from eccbias.harness import Generator, SIGN_PLAN, MESSAGES

_CURVE_ARG = {'P-224': 'P-224', 'P-256': 'P-256', 'P-384': 'P-384', 'P-521': 'P-521',
              'secp256k1': 'secp256k1', 'brainpoolP256r1': 'brainpoolP256r1',
              'brainpoolP384r1': 'brainpoolP384r1', 'brainpoolP512r1': 'brainpoolP512r1'}
_ECPARAM_NAME = dict(_CURVE_ARG, **{'P-224': 'secp224r1', 'P-256': 'prime256v1', 'P-384': 'secp384r1',
                                    'P-521': 'secp521r1'})
_RAW_ALGS = {'X25519': 'X25519', 'X448': 'X448', 'Ed25519': 'ED25519', 'Ed448': 'ED448'}


class OpenSSLGenpkey(Generator):

    library = 'OpenSSL'
    binary = 'openssl'

    def __init__(self, name, **options):
        super().__init__(name, **options)
        self.binary = options.get('binary', shutil.which('openssl') or 'openssl')

    def version(self):
        out = subprocess.run([self.binary, 'version'], check=True, capture_output=True, text=True).stdout
        return out.split()[1]

    def curves(self):
        return list(_CURVE_ARG) + list(_RAW_ALGS)

    def _gen_cmd(self, curve):
        if curve in _RAW_ALGS:
            return [self.binary, 'genpkey', '-algorithm', _RAW_ALGS[curve]]
        return [self.binary, 'genpkey', '-algorithm', 'EC', '-pkeyopt', 'ec_paramgen_curve:' + _CURVE_ARG[curve],
                '-pkeyopt', 'ec_param_enc:named_curve']

    def generate(self, curve, count, sign=True):
        with tempfile.TemporaryDirectory(prefix='eccbias-openssl-') as tmp:
            msg_paths = []
            for i, m in enumerate(MESSAGES):
                p = os.path.join(tmp, 'msg{}'.format(i))
                with open(p, 'wb') as f:
                    f.write(m)
                msg_paths.append(p)
            for i in range(count):
                pem = subprocess.run(self._gen_cmd(curve), check=True, capture_output=True).stdout
                key = ECKey.import_standard_format(pem)
                key['id'] = i
                if sign and curve in _CURVE_ARG:
                    key_path = os.path.join(tmp, 'key.pem')
                    with open(key_path, 'wb') as f:
                        f.write(pem)
                    self._sign(key, key_path, msg_paths)
                yield key

    def major(self):
        try:
            return int(self.version().split('.')[0])
        except ValueError:
            return 0

    def _sign(self, key, key_path, msg_paths):
        import hashlib
        for msg_id, _ in SIGN_PLAN:
            if self.major() >= 3:
                cmd = [self.binary, 'pkeyutl', '-sign', '-inkey', key_path, '-rawin', '-digest', 'sha256',
                       '-in', msg_paths[msg_id]]
            else:
                # OpenSSL 1.x: `pkeyutl -rawin` is EdDSA-only; `dgst -sign` hashes and calls ECDSA_do_sign
                cmd = [self.binary, 'dgst', '-sha256', '-sign', key_path, msg_paths[msg_id]]
            sig = subprocess.run(cmd, check=True, capture_output=True).stdout
            key.add_signature(sig, hashlib.sha256(MESSAGES[msg_id]).digest(), 'sha256', msg_id=msg_id)


class OpenSSLEcparam(OpenSSLGenpkey):

    def curves(self):
        return list(_ECPARAM_NAME)

    def _gen_cmd(self, curve):
        return [self.binary, 'ecparam', '-genkey', '-name', _ECPARAM_NAME[curve], '-noout']
