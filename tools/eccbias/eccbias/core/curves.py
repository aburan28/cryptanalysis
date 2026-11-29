"""Curve parameters the features need: the group order n (and so the scalar width L = bitlen(n)).

Only the order is needed by the scalar features; the point coordinates are kept in the key for the
encoding features and for consistency checks (d*G == Q) where the `cryptography` package knows the curve.

Montgomery/Edwards keys (X25519, X448, Ed25519, Ed448) are stored as raw byte strings, not as reduced
scalars. For them `width` is the stored width in bits (256 or 448/456) and `order` is the prime-order
subgroup size; the features look at the stored bytes as a little-endian integer, so clamping and seed
structure are visible.
"""

from dataclasses import dataclass


@dataclass(frozen=True)
class Curve:
    name: str           # canonical name used in datasets and feature names
    order: int          # order n of the base point (prime)
    width: int          # bit width the scalar is read in (bitlen(n) for Weierstrass, stored width otherwise)
    kind: str           # 'weierstrass' | 'montgomery' | 'edwards' | 'toy'
    little_endian: bool = False  # scalar byte order in the native encoding
    aliases: tuple = ()

    @property
    def wrap_bound(self):
        """2^width - n: scalars below it get double mass under 'random width bits mod n'."""
        return (1 << self.width) - self.order


_CURVES = [
    Curve('P-224', 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFF16A2E0B8F03E13DD29455C5C2A3D, 224, 'weierstrass',
          aliases=('secp224r1', 'prime224v1', 'nistp224')),
    Curve('P-256', 0xFFFFFFFF00000000FFFFFFFFFFFFFFFFBCE6FAADA7179E84F3B9CAC2FC632551, 256, 'weierstrass',
          aliases=('secp256r1', 'prime256v1', 'nistp256')),
    Curve('P-384', 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFC7634D81F4372DDF581A0DB248B0A77AECEC196ACCC52973,
          384, 'weierstrass', aliases=('secp384r1', 'nistp384')),
    Curve('P-521',
          0x01FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFA51868783BF2F966B7FCC0148F709A5D03BB5C9B8899C47AEBB6FB71E91386409,
          521, 'weierstrass', aliases=('secp521r1', 'nistp521')),
    Curve('secp256k1', 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141, 256, 'weierstrass',
          aliases=('k256',)),
    Curve('brainpoolP256r1', 0xA9FB57DBA1EEA9BC3E660A909D838D718C397AA3B561A6F7901E0E82974856A7, 256, 'weierstrass'),
    Curve('brainpoolP384r1',
          0x8CB91E82A3386D280F5D6F7E50E641DF152F7109ED5456B31F166E6CAC0425A7CF3AB6AF6B7FC3103B883202E9046565, 384,
          'weierstrass'),
    Curve('brainpoolP512r1',
          0xAADD9DB8DBE9C48B3FD4E6AE33C9FC07CB308DB3B3C9D20ED6639CCA70330870553E5C414CA92619418661197FAC10471DB1D381085DDADDB58796829CA90069,
          512, 'weierstrass'),
    # Montgomery / Edwards: stored as 32 (or 56/57) little-endian bytes.
    Curve('X25519', 2**252 + 27742317777372353535851937790883648493, 256, 'montgomery', little_endian=True,
          aliases=('curve25519', 'cv25519')),
    Curve('Ed25519', 2**252 + 27742317777372353535851937790883648493, 256, 'edwards', little_endian=True,
          aliases=('ed25519',)),
    Curve('X448', 2**446 - 13818066809895115352007386748515426880336692474882178609894547503885, 448, 'montgomery',
          little_endian=True, aliases=('curve448',)),
    Curve('Ed448', 2**446 - 13818066809895115352007386748515426880336692474882178609894547503885, 456, 'edwards',
          little_endian=True),
]

_BY_NAME = {}
for _c in _CURVES:
    _BY_NAME[_c.name.lower()] = _c
    for _a in _c.aliases:
        _BY_NAME[_a.lower()] = _c


class CurveException(Exception):
    pass


def toy_curve(order, name=None):
    """A synthetic order for positive controls. The width is bitlen(order)."""
    return Curve(name or 'toy-{:x}'.format(order)[:24], order, order.bit_length(), 'toy')


def get_curve(name, order=None):
    """Look a curve up by any alias; a toy curve is given by its order (hex string allowed)."""
    if name is None:
        raise CurveException('Curve name missing')
    key = str(name).lower()
    if key in _BY_NAME:
        return _BY_NAME[key]
    if key.startswith('toy') and order is not None:
        return toy_curve(int(order, 16) if isinstance(order, str) else int(order), name)
    raise CurveException('Unknown curve "{}"'.format(name))


def known_curves():
    return list(_CURVES)
