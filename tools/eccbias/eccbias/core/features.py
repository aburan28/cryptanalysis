"""Features (transformations) of EC keys and signatures, and the distributions of their values.

A transformation is a JSON document:

    {"name": "scalar_v1", "level": "key",
     "features": [{"name": "msb5", "fn": "msb", "input": "d", "bits": 5}, ...]}

`level` says what one feature vector describes: a key ("key": inputs d, enc.*) or one signature made
with a key ("sig": inputs k, r, s, sig.*, plus d). Applying a key-level transformation to a key gives
one tuple; a signature-level one gives one tuple per signature. Each feature declares its finite value
set so that a classification table can enumerate all combinations.

Scalars are read in the curve's width W = bitlen(n) (stored width for Montgomery/Edwards keys), so a
"most significant bits" feature means the top bits of the fixed-width encoding, which is where the
generation method shows: rejection sampling, modular reduction, forced top bit, clamping and seed
structure all leave different marks there. Compare RSABias, where the same role is played by the top
bits of p and q.
"""

import json
import math
from collections import Counter


class TransformationException(Exception):
    pass


# --- feature functions ----------------------------------------------------------------------
# Each takes (value, ctx, params) where ctx has 'curve', 'key' and, at signature level, 'sig'.

def _width(ctx):
    return ctx['curve'].width


def fn_msb(value, ctx, p):
    bits = int(p.get('bits', 5))
    skip = int(p.get('skip', 0))
    w = _width(ctx)
    if value >= (1 << w):
        return 'over'   # outside the width: the implementation stored something longer than n
    return (value >> max(w - skip - bits, 0)) & ((1 << bits) - 1)


def fn_lsb(value, ctx, p):
    bits = int(p.get('bits', 3))
    return value & ((1 << bits) - 1)


def fn_bitlen_deficit(value, ctx, p):
    cap = int(p.get('cap', 4))
    d = _width(ctx) - value.bit_length()
    if d < 0:
        return -1
    return min(d, cap)


def fn_below_wrap(value, ctx, p):
    """True when value < 2^W - n: the region that 'W random bits mod n' hits twice as often."""
    return value < ctx['curve'].wrap_bound


def fn_half(value, ctx, p):
    return value < ctx['curve'].order // 2


def fn_clamped(value, ctx, p):
    """X25519-style clamp: low 3 bits clear, bit W-2 set, bit W-1 clear."""
    w = _width(ctx)
    return (value & 7) == 0 and (value >> (w - 2)) & 1 == 1 and (value >> (w - 1)) & 1 == 0


def fn_mod(value, ctx, p):
    return value % int(p.get('m', 3))


def fn_valid(value, ctx, p):
    """'zero', 'over' (>= n) or 'ok' for a scalar meant to lie in [1, n-1]."""
    if value == 0:
        return 'zero'
    if value >= ctx['curve'].order:
        return 'over'
    return 'ok'


def fn_low_s(value, ctx, p):
    return value * 2 < ctx['curve'].order


def fn_int_len_class(value, ctx, p):
    """DER INTEGER content length relative to ceil(W/8): -1 stripped, 0 exact, 1 sign byte."""
    base = (_width(ctx) + 7) // 8
    diff = int(value) - base
    if diff < -1:
        return -2
    if diff > 1:
        return 2
    return diff


def fn_bool(value, ctx, p):
    return bool(value)


def fn_identity(value, ctx, p):
    return value


def fn_deterministic(value, ctx, p):
    """Key level: do two signatures over the same message share r? None when no pair exists."""
    sigs = ctx['key'].get('sigs') or []
    by_msg = {}
    for s in sigs:
        if 'msg_id' in s:
            by_msg.setdefault(s['msg_id'], []).append(s['r'])
    pairs = [v for v in by_msg.values() if len(v) >= 2]
    if not pairs:
        return None
    return all(len(set(v)) == 1 for v in pairs)


def naf_weight(v):
    """Number of nonzero digits of the non-adjacent form of v."""
    w = 0
    while v:
        if v & 1:
            w += 1
            v -= 2 - (v & 3)  # digit +1 when v = 1 mod 4, -1 when v = 3 mod 4
        v >>= 1
    return w


def _weight_z(weight, mean, sd, cap):
    z = int(math.floor((weight - mean) / sd + 0.5))
    return max(-cap, min(cap, z))


def fn_naf_z(value, ctx, p):
    """NAF weight of d as a rounded z-score (uniform W-bit: mean W/3, variance 2W/27), clipped at +-cap."""
    w = _width(ctx)
    return _weight_z(naf_weight(value), w / 3.0, math.sqrt(2.0 * w / 27.0), int(p.get('cap', 4)))


def fn_naf_low(value, ctx, p):
    """NAF weight below W/4: the scalars Bouncy Castle's ECKeyPairGenerator rejects (minWeight = bitLength >>> 2)."""
    return naf_weight(value) < (_width(ctx) >> 2)


def fn_hamming_z(value, ctx, p):
    """Hamming weight of d as a rounded z-score (uniform W-bit: mean W/2, variance W/4), clipped at +-cap."""
    w = _width(ctx)
    return _weight_z(bin(value).count('1'), w / 2.0, math.sqrt(w / 4.0), int(p.get('cap', 4)))


FUNCTIONS = {
    'msb': (fn_msb, lambda p, c: list(range(1 << int(p.get('bits', 5)))) + ['over']),
    'lsb': (fn_lsb, lambda p, c: list(range(1 << int(p.get('bits', 3))))),
    'bitlen_deficit': (fn_bitlen_deficit, lambda p, c: [-1] + list(range(int(p.get('cap', 4)) + 1))),
    'below_wrap': (fn_below_wrap, lambda p, c: [False, True]),
    'half': (fn_half, lambda p, c: [False, True]),
    'clamped': (fn_clamped, lambda p, c: [False, True]),
    'mod': (fn_mod, lambda p, c: list(range(int(p.get('m', 3))))),
    'valid': (fn_valid, lambda p, c: ['ok', 'zero', 'over']),
    'low_s': (fn_low_s, lambda p, c: [False, True]),
    'int_len_class': (fn_int_len_class, lambda p, c: [-2, -1, 0, 1, 2]),
    'bool': (fn_bool, lambda p, c: [False, True]),
    'identity': (fn_identity, lambda p, c: p.get('values')),
    'deterministic': (fn_deterministic, lambda p, c: [None, False, True]),
    'naf_z': (fn_naf_z, lambda p, c: list(range(-int(p.get('cap', 4)), int(p.get('cap', 4)) + 1))),
    'naf_low': (fn_naf_low, lambda p, c: [False, True]),
    'hamming_z': (fn_hamming_z, lambda p, c: list(range(-int(p.get('cap', 4)), int(p.get('cap', 4)) + 1))),
}


class Feature:

    def __init__(self, spec):
        self.name = spec['name']
        self.fn_name = spec['fn']
        if self.fn_name not in FUNCTIONS:
            raise TransformationException('Unknown feature function "{}"'.format(self.fn_name))
        self.fn, self.values_fn = FUNCTIONS[self.fn_name]
        self.input = spec.get('input', 'd')
        self.params = {k: v for k, v in spec.items() if k not in ('name', 'fn', 'input')}
        self.spec = spec

    def values(self, curve=None):
        v = self.values_fn(self.params, curve)
        if v is None:
            raise TransformationException('Feature "{}" has no finite value set; give "values"'.format(self.name))
        return v

    def resolve_input(self, ctx):
        src = self.input
        key = ctx['key']
        sig = ctx.get('sig')
        if src == 'd':
            return key.get('d')
        if src in ('k', 'kc', 'r', 's', 'z'):
            return None if sig is None else sig.get(src)
        if src == 'key':
            return key
        if src.startswith('enc.'):
            return (key.get('enc') or {}).get(src[4:])
        if src.startswith('sig.'):
            return None if sig is None else sig.get(src[4:])
        return key.get(src)

    def compute(self, ctx):
        value = self.resolve_input(ctx)
        if value is None and self.fn_name not in ('deterministic', 'identity'):
            return None
        return self.fn(value, ctx, self.params)


class Transformation:

    def __init__(self, spec):
        self.name = spec['name']
        self.level = spec.get('level', 'key')
        if self.level not in ('key', 'sig'):
            raise TransformationException('level must be "key" or "sig"')
        self.features = [Feature(f) for f in spec['features']]
        self.spec = spec
        names = [f.name for f in self.features]
        if len(set(names)) != len(names):
            raise TransformationException('Duplicate feature names')

    @staticmethod
    def load(path):
        with open(path) as f:
            return Transformation(json.load(f))

    @property
    def feature_names(self):
        return [f.name for f in self.features]

    def values(self, curve=None):
        return [f.values(curve) for f in self.features]

    def _vector(self, ctx):
        return tuple(f.compute(ctx) for f in self.features)

    def apply(self, key):
        """One tuple for a key-level transformation; a list of tuples (one per signature) otherwise."""
        cache_name = '__' + self.name
        if cache_name in key:
            return key[cache_name]
        ctx = {'key': key, 'curve': key.curve}
        if self.level == 'key':
            out = self._vector(ctx)
        else:
            out = []
            for sig in key.get('sigs') or []:
                ctx['sig'] = sig
                out.append(self._vector(ctx))
        key[cache_name] = out
        return out

    def vectors(self, key):
        """Always a list of vectors, whatever the level."""
        out = self.apply(key)
        return [out] if self.level == 'key' else list(out)


def _key_to_str(vector):
    return json.dumps(list(vector))


def _str_to_key(s):
    return tuple(json.loads(s))


class Distribution:
    """Counts of feature vectors of one transformation over one source."""

    def __init__(self, trans_name, feature_names, counts=None, level='key'):
        self.name = trans_name
        self.feature_names = list(feature_names)
        self.level = level
        self.counts = Counter(counts or {})

    @staticmethod
    def tally(trans, vectors):
        d = Distribution(trans.name, trans.feature_names, level=trans.level)
        d.counts.update(tuple(v) for v in vectors)
        return d

    @property
    def total(self):
        return sum(self.counts.values())

    def normalized(self):
        t = self.total
        return {k: v / t for k, v in self.counts.items()} if t else {}

    def marginal(self, i):
        c = Counter()
        for k, v in self.counts.items():
            c[(k[i],)] += v  # a one-feature distribution still has 1-tuples as vectors
        return Distribution(self.name + '/' + self.feature_names[i], [self.feature_names[i]], c, self.level)

    def marginals(self):
        return [self.marginal(i) for i in range(len(self.feature_names))]

    def distance(self, other, norm=1):
        """L_norm distance between the normalised distributions (norm 1 = 2 x total variation)."""
        if self.name != other.name:
            raise TransformationException('Cannot compare {} with {}'.format(self.name, other.name))
        a, b = self.normalized(), other.normalized()
        keys = set(a) | set(b)
        if norm == 1:
            return sum(abs(a.get(k, 0) - b.get(k, 0)) for k in keys)
        return sum(abs(a.get(k, 0) - b.get(k, 0)) ** norm for k in keys) ** (1.0 / norm)

    def tvd(self, other):
        return self.distance(other, 1) / 2

    def add(self, other):
        if self.name != other.name:
            raise TransformationException('Cannot add {} with {}'.format(self.name, other.name))
        out = Distribution(self.name, self.feature_names, self.counts, self.level)
        out.counts.update(other.counts)
        return out

    def to_dict(self):
        return {'transformation': self.name, 'level': self.level, 'features': self.feature_names,
                'records': self.total,
                'counts': {_key_to_str(k): v for k, v in sorted(self.counts.items(), key=lambda kv: -kv[1])}}

    @staticmethod
    def from_dict(d):
        return Distribution(d['transformation'], d['features'],
                            {_str_to_key(k): v for k, v in d['counts'].items()}, d.get('level', 'key'))

    def save(self, path):
        with open(path, 'w') as f:
            json.dump(self.to_dict(), f, indent=1)

    @staticmethod
    def load(path):
        with open(path) as f:
            return Distribution.from_dict(json.load(f))

    def entropy_bits(self):
        return -sum(p * math.log2(p) for p in self.normalized().values() if p > 0)
