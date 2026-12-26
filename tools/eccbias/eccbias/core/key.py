"""ECKey: a dictionary holding one elliptic-curve private key, its public point, encoding facts and
signatures made with it, plus import from the formats the tool accepts.

Fields (all optional except curve and d):
  id        record number in its dataset
  curve     canonical curve name (see curves.py); toy curves carry 'order' too
  d         the private scalar as stored (int). For Montgomery/Edwards keys the stored bytes read as a
            little-endian integer (the clamped/unclamped raw scalar, or the Ed25519 seed).
  x, y      public point coordinates (int) for Weierstrass curves; 'pub' raw public bytes otherwise
  enc       dict from der.describe_private_key (container, params, point_prefix, priv_len, ...)
  sigs      list of dicts: {'z': int hash as used, 'hash': 'sha256', 'r','s', 'r_len','s_len',...,
            'k': recovered nonce (int) when d is known, 'msg_id': which message}
  t         generation time in ms, if the harness recorded it

Computed features are cached in the dict under the feature's name, as in RSABias.
"""

import json
import hashlib

from eccbias.core import curves, der


class KeyException(Exception):
    pass


class ECKey(dict):

    @property
    def curve(self):
        return curves.get_curve(self.get('curve'), self.get('order'))

    def export_dict(self):
        out = {}
        for k, v in self.items():
            if k in ('d', 'x', 'y', 'order') and isinstance(v, int):
                out[k] = format(v, 'x')
            elif k == 'sigs':
                out[k] = [{sk: (format(sv, 'x') if isinstance(sv, int) and sk in ('r', 's', 'z', 'k') else sv)
                           for sk, sv in sig.items()} for sig in v]
            elif isinstance(v, bytes):
                out[k] = v.hex()
            else:
                out[k] = v
        return out

    def export_json(self):
        return json.dumps(self.export_dict(), sort_keys=True)

    @staticmethod
    def import_dict(d):
        if not d:
            raise KeyException('Key dictionary is None or empty')
        key = ECKey()
        for k, v in d.items():
            if k in ('d', 'x', 'y', 'order') and isinstance(v, str):
                key[k] = int(v, 16)
            elif k == 'sigs':
                key[k] = [{sk: (int(sv, 16) if isinstance(sv, str) and sk in ('r', 's', 'z', 'k') else sv)
                           for sk, sv in sig.items()} for sig in v]
            elif k == 'pub' and isinstance(v, str):
                key[k] = bytes.fromhex(v)
            else:
                key[k] = v
        if 'curve' not in key or 'd' not in key:
            raise KeyException('A key needs at least "curve" and "d"')
        return key

    @staticmethod
    def import_json(s):
        return ECKey.import_dict(json.loads(s))

    # --- standard formats -------------------------------------------------------------------

    @staticmethod
    def import_standard_format(data, password=None):
        """Import one private key from PEM or DER (SEC1, PKCS#8, OpenSSH), keeping encoding facts.

        The scalar is taken as the implementation stored it. For Weierstrass curves `cryptography`
        gives the integer; for X25519/Ed25519/X448/Ed448 the raw private bytes are read little-endian,
        which keeps clamping and seed structure visible.
        """
        from cryptography.hazmat.primitives import serialization
        from cryptography.hazmat.primitives.asymmetric import ec, x25519, x448, ed25519, ed448

        if isinstance(data, str):
            data = data.encode()
        label = None
        der_bytes = None
        if b'-----BEGIN' in data:
            blocks = list(der.pem_blocks(data.decode('utf-8', 'replace')))
            if not blocks:
                raise KeyException('No PEM block found')
            label, der_bytes = blocks[0]
            if label == 'OPENSSH PRIVATE KEY':
                priv = serialization.load_ssh_private_key(data, password)
                enc = {'container': 'openssh'}
            else:
                priv = serialization.load_pem_private_key(data, password)
                enc = der.describe_private_key(der_bytes) if not label.startswith('ENCRYPTED') else {
                    'container': 'pkcs8-encrypted'}
                enc['pem_label'] = label
        else:
            priv = serialization.load_der_private_key(data, password)
            try:
                enc = der.describe_private_key(data)
            except der.DERException:
                enc = {'container': 'unknown'}
        key = ECKey()
        key['enc'] = enc
        if isinstance(priv, ec.EllipticCurvePrivateKey):
            nums = priv.private_numbers()
            name = der.CURVE_OIDS.get(enc.get('curve_oid', ''), None) or priv.curve.name
            key['curve'] = curves.get_curve(name).name
            key['d'] = nums.private_value
            key['x'] = nums.public_numbers.x
            key['y'] = nums.public_numbers.y
        elif isinstance(priv, (x25519.X25519PrivateKey, x448.X448PrivateKey,
                               ed25519.Ed25519PrivateKey, ed448.Ed448PrivateKey)):
            raw = priv.private_bytes(serialization.Encoding.Raw, serialization.PrivateFormat.Raw,
                                     serialization.NoEncryption())
            for cls, cname in ((x25519.X25519PrivateKey, 'X25519'), (x448.X448PrivateKey, 'X448'),
                               (ed25519.Ed25519PrivateKey, 'Ed25519'), (ed448.Ed448PrivateKey, 'Ed448')):
                if isinstance(priv, cls):
                    key['curve'] = cname
            key['d'] = int.from_bytes(raw, 'little')
            key['pub'] = priv.public_key().public_bytes(serialization.Encoding.Raw,
                                                        serialization.PublicFormat.Raw)
        else:
            raise KeyException('Not an elliptic-curve private key ({})'.format(type(priv).__name__))
        return key

    # --- signatures -------------------------------------------------------------------------

    def add_signature(self, sig_der, digest, hash_name='sha256', msg_id=None, raw=None):
        """Attach an ECDSA signature (DER, or raw r||s when raw=True) over a message digest.

        The nonce k = (z + r d) / s mod n is recovered from d, which is the private-key analogue of
        RSABias reading p and q: the nonce generator is where ECDSA implementations differ most.
        """
        c = self.curve
        if raw:
            half = len(sig_der) // 2
            info = {'r': int.from_bytes(sig_der[:half], 'big'), 's': int.from_bytes(sig_der[half:], 'big'),
                    'r_len': half, 's_len': half, 'format': 'raw'}
        else:
            info = der.describe_ecdsa_signature(sig_der)
            info['format'] = 'der'
        z = truncate_hash(digest, c.order)
        info['z'] = z
        info['hash'] = hash_name
        if msg_id is not None:
            info['msg_id'] = msg_id
        r, s = info['r'], info['s']
        if 0 < s < c.order and 0 < r < c.order:
            k = (z + r * self['d']) * pow(s, -1, c.order) % c.order
            info['k'] = k
            # (r, s) and (r, n - s) are both valid, and an implementation that normalises s to the low
            # half has in effect replaced k by n - k. kc = min(k, n - k) is the same for both, so the
            # nonce features read kc and stay comparable between normalising and non-normalising code.
            info['kc'] = min(k, c.order - k)
        self.setdefault('sigs', []).append(info)
        return info

    def fingerprint(self):
        """SHA-256 of the public point / bytes: identifies the key without exposing the scalar."""
        if 'x' in self and 'y' in self:
            data = self['x'].to_bytes((self['x'].bit_length() + 7) // 8 or 1, 'big') + \
                self['y'].to_bytes((self['y'].bit_length() + 7) // 8 or 1, 'big')
        elif 'pub' in self:
            data = self['pub']
        else:
            data = str(self['d']).encode()
        return hashlib.sha256(data).hexdigest()


def truncate_hash(digest, order):
    """FIPS 186-4 6.4: z is the leftmost min(bitlen(n), hashlen) bits of the digest."""
    z = int.from_bytes(digest, 'big')
    excess = len(digest) * 8 - order.bit_length()
    if excess > 0:
        z >>= excess
    return z
