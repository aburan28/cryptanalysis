"""A minimal DER reader, enough to describe how a key or signature was encoded.

The `cryptography` package parses keys for us but normalises away the encoding choices (compressed
point or not, named curve or explicit parameters, optional fields present or not, fixed-width or
stripped octet strings). Those choices are implementation fingerprints, so this module reads the raw
TLV structure without interpreting the cryptography.
"""

import base64
import re


class DERException(Exception):
    pass


def read_tlv(data, pos=0):
    """Return (tag, header_len, content, next_pos) of the TLV at pos."""
    if pos >= len(data):
        raise DERException('Unexpected end of data')
    tag = data[pos]
    i = pos + 1
    if tag & 0x1F == 0x1F:
        raise DERException('Multi-byte tags not supported')
    if i >= len(data):
        raise DERException('Truncated length')
    first = data[i]
    i += 1
    if first < 0x80:
        length = first
    else:
        n = first & 0x7F
        if n == 0 or n > 4 or i + n > len(data):
            raise DERException('Bad length encoding')
        length = int.from_bytes(data[i:i + n], 'big')
        i += n
    if i + length > len(data):
        raise DERException('Content runs past the end')
    return tag, i - pos, data[i:i + length], i + length


def children(content):
    """Split a constructed value's content into its TLVs: list of (tag, content_bytes, raw_tlv)."""
    out = []
    pos = 0
    while pos < len(content):
        tag, hlen, inner, nxt = read_tlv(content, pos)
        out.append((tag, inner, content[pos:nxt]))
        pos = nxt
    return out


def pem_blocks(text):
    """Yield (label, der_bytes) for every PEM block in text."""
    for m in re.finditer(r'-----BEGIN ([^-]+)-----(.*?)-----END \1-----', text, re.S):
        label = m.group(1).strip()
        body = ''.join(line.strip() for line in m.group(2).splitlines()
                       if line.strip() and ':' not in line)
        yield label, base64.b64decode(body)


def integer_info(content):
    """Describe a DER INTEGER content: value, length in bytes, and padding facts."""
    if not content:
        raise DERException('Empty INTEGER')
    value = int.from_bytes(content, 'big', signed=True)
    return {
        'value': value,
        'len': len(content),
        # a leading 0x00 followed by a byte < 0x80 is a non-minimal (non-DER) encoding
        'leading_zero_nonminimal': len(content) > 1 and content[0] == 0 and content[1] < 0x80,
        'negative': value < 0,
    }


def describe_private_key(der):
    """Describe the structure of a DER-encoded private key without parsing the cryptography.

    Returns a dict with:
      container: 'sec1' (RFC 5915 ECPrivateKey) | 'pkcs8' | 'unknown'
      pkcs8_version, pkcs8_attributes: for PKCS#8
      algorithm: 'ec' | 'x25519' | 'ed25519' | 'x448' | 'ed448' | OID string
      params: 'named' | 'explicit' | 'absent' (EC only; where the parameters sit)
      sec1_params, sec1_pubkey: whether the optional fields of ECPrivateKey are present
      point_prefix: first byte of the public point if present (4 uncompressed, 2/3 compressed)
      priv_len: length of the private scalar OCTET STRING content (fixed width or stripped)
    """
    info = {'container': 'unknown'}
    tag, _, content, _ = read_tlv(der)
    if tag != 0x30:
        raise DERException('Not a SEQUENCE')
    items = children(content)
    if not items:
        raise DERException('Empty SEQUENCE')
    # SEC1 ECPrivateKey: INTEGER 1, OCTET STRING, [0] params, [1] pubkey
    if (items[0][0] == 0x02 and items[0][1] == b'\x01' and len(items) >= 2 and items[1][0] == 0x04):
        info['container'] = 'sec1'
        info['algorithm'] = 'ec'
        _describe_ecprivatekey(items, info, prefix='sec1_')
        info['priv_len'] = info['sec1_priv_len']
        return info
    # PKCS#8 PrivateKeyInfo: INTEGER version, AlgorithmIdentifier, OCTET STRING, [0] attributes, [1] pubkey
    if items[0][0] == 0x02 and len(items) >= 3 and items[1][0] == 0x30 and items[2][0] == 0x04:
        info['container'] = 'pkcs8'
        info['pkcs8_version'] = int.from_bytes(items[0][1], 'big')
        info['pkcs8_attributes'] = any(t == 0xA0 for t, _, _ in items[3:])
        info['pkcs8_pubkey'] = any(t == 0x81 or t == 0xA1 for t, _, _ in items[3:])
        alg = children(items[1][1])
        oid = oid_to_str(alg[0][1]) if alg and alg[0][0] == 0x06 else None
        info['algorithm'] = _ALG_OIDS.get(oid, oid)
        if info['algorithm'] == 'ec':
            if len(alg) < 2:
                info['params'] = 'absent'
            elif alg[1][0] == 0x06:
                info['params'] = 'named'
                info['curve_oid'] = oid_to_str(alg[1][1])
            elif alg[1][0] == 0x30:
                info['params'] = 'explicit'
            else:
                info['params'] = 'other'
            inner_tag, _, inner_content, _ = read_tlv(items[2][1])
            if inner_tag == 0x30:
                _describe_ecprivatekey(children(inner_content), info, prefix='sec1_')
                info['priv_len'] = info['sec1_priv_len']
        else:
            # CurvePrivateKey ::= OCTET STRING inside the OCTET STRING (RFC 8410)
            try:
                inner_tag, _, inner_content, _ = read_tlv(items[2][1])
                info['priv_len'] = len(inner_content) if inner_tag == 0x04 else len(items[2][1])
            except DERException:
                info['priv_len'] = len(items[2][1])
        return info
    return info


def _describe_ecprivatekey(items, info, prefix=''):
    info[prefix + 'priv_len'] = len(items[1][1])
    info[prefix + 'params'] = False
    info[prefix + 'pubkey'] = False
    for tag, inner, _ in items[2:]:
        if tag == 0xA0:
            info[prefix + 'params'] = True
            sub = children(inner)
            if sub and sub[0][0] == 0x06:
                # PKCS#8 already said where the parameters sit; for SEC1 this is the only place
                info.setdefault('params', 'named')
                info.setdefault('curve_oid', oid_to_str(sub[0][1]))
            elif sub and sub[0][0] == 0x30:
                info.setdefault('params', 'explicit')
        elif tag == 0xA1:
            info[prefix + 'pubkey'] = True
            sub = children(inner)
            if sub and sub[0][0] == 0x03 and len(sub[0][1]) > 1:
                info['point_prefix'] = sub[0][1][1]
    if 'params' not in info:
        info['params'] = 'absent'


def oid_to_str(content):
    if not content:
        return ''
    first = content[0]
    parts = [str(first // 40), str(first % 40)]
    value = 0
    for b in content[1:]:
        value = (value << 7) | (b & 0x7F)
        if not b & 0x80:
            parts.append(str(value))
            value = 0
    return '.'.join(parts)


_ALG_OIDS = {
    '1.2.840.10045.2.1': 'ec',
    '1.3.101.110': 'x25519',
    '1.3.101.111': 'x448',
    '1.3.101.112': 'ed25519',
    '1.3.101.113': 'ed448',
}

CURVE_OIDS = {
    '1.2.840.10045.3.1.7': 'P-256',
    '1.3.132.0.34': 'P-384',
    '1.3.132.0.35': 'P-521',
    '1.3.132.0.33': 'P-224',
    '1.3.132.0.10': 'secp256k1',
    '1.3.36.3.3.2.8.1.1.7': 'brainpoolP256r1',
    '1.3.36.3.3.2.8.1.1.11': 'brainpoolP384r1',
    '1.3.36.3.3.2.8.1.1.13': 'brainpoolP512r1',
}


def describe_ecdsa_signature(der):
    """Describe a DER ECDSA-Sig-Value: r, s and how their INTEGERs were encoded."""
    tag, _, content, end = read_tlv(der)
    if tag != 0x30:
        raise DERException('Signature is not a SEQUENCE')
    items = children(content)
    if len(items) != 2 or items[0][0] != 0x02 or items[1][0] != 0x02:
        raise DERException('Signature is not two INTEGERs')
    r = integer_info(items[0][1])
    s = integer_info(items[1][1])
    return {
        'r': r['value'], 's': s['value'],
        'r_len': r['len'], 's_len': s['len'],
        'r_nonminimal': r['leading_zero_nonminimal'], 's_nonminimal': s['leading_zero_nonminimal'],
        'r_negative': r['negative'], 's_negative': s['negative'],
        'trailing_bytes': len(der) - end,
    }
