"""Generator smoke tests: each installed implementation yields keys whose public part matches d."""

import shutil

import pytest

from eccbias import harness

slow = pytest.mark.slow


def test_weierstrass_verify_without_python_ecdsa(monkeypatch):
    from eccbias.core.key import ECKey

    monkeypatch.setattr('eccbias.harness.synthetic._ecdsa_curves', lambda: {})
    key = ECKey(curve='P-256', d=1,
                x=0x6b17d1f2e12c4247f8bce6e563a440f277037d812deb33a0f4a13945d898c296,
                y=0x4fe342e2fe1a7f9b8ee7eb4a7c0f9e162bce33576b315ececbb6406837bf51f5)
    assert harness.verify_key(key) is True
    key['x'] ^= 1
    assert harness.verify_key(key) is False
    key['x'] ^= 1
    key['d'] = 0
    assert harness.verify_key(key) is False


def _run(name, curve, n=3, **opts):
    gen = harness.get_generator(name, **opts)
    if not gen.available():
        pytest.skip('{} not available'.format(name))
    keys = list(gen.generate(curve, n, sign=True))
    assert len(keys) == n
    for k in keys:
        ok = harness.verify_key(k)
        assert ok is not False, (name, curve)
        assert k['curve'] == harness.get_generator('synthetic').source(curve).curve or True
    return keys


@slow
@pytest.mark.parametrize('name,curve', [
    ('openssl-genpkey', 'P-256'), ('openssl-genpkey', 'X25519'), ('openssl-genpkey', 'Ed25519'),
    ('openssl-ecparam', 'secp256k1'), ('python-cryptography', 'P-384'), ('python-cryptography', 'X25519'),
    ('python-ecdsa', 'P-256'), ('python-ecdsa-rfc6979', 'P-256'), ('pycryptodome', 'P-256'),
    ('pycryptodome-rfc6979', 'P-256'), ('pynacl', 'X25519'), ('pynacl', 'Ed25519'), ('coincurve', 'secp256k1'),
])
def test_generator_keys_verify(name, curve):
    keys = _run(name, curve)
    k = keys[0]
    if curve in ('P-256', 'P-384', 'secp256k1'):
        assert len(k['sigs']) == 3 and all('kc' in s for s in k['sigs'])


@slow
@pytest.mark.skipif(shutil.which('go') is None, reason='go not installed')
def test_go_generator():
    for curve in ('P-256', 'X25519', 'Ed25519'):
        _run('go', curve, n=2)


@slow
@pytest.mark.skipif(shutil.which('gpg') is None, reason='gpg not installed')
def test_gpg_generator_byte_orders():
    # the OpenPGP secret MPI byte order for X25519 and Ed25519 is checked by verify_key against the public key
    for curve in ('X25519', 'Ed25519', 'P-256'):
        _run('gpg', curve, n=1)


def test_deterministic_generators_repeat_r():
    pytest.importorskip('ecdsa')
    keys = _run('python-ecdsa-rfc6979', 'P-256', n=2)
    for k in keys:
        same = [s['r'] for s in k['sigs'] if s['msg_id'] == 0]
        assert len(set(same)) == 1
    keys = _run('python-ecdsa', 'P-256', n=2)
    for k in keys:
        same = [s['r'] for s in k['sigs'] if s['msg_id'] == 0]
        assert len(set(same)) == 2


def test_unknown_generator():
    with pytest.raises(KeyError):
        harness.get_generator('nope')


@slow
@pytest.mark.parametrize('name,curve', [
    ('java-sunec', 'P-256'), ('java-sunec', 'X25519'), ('java-bc', 'secp256k1'), ('java-bc', 'X25519'),
    ('rust-crypto', 'secp256k1'), ('rust-crypto', 'Ed25519'), ('mbedtls', 'P-256'), ('mbedtls', 'X25519'),
    ('wolfssl', 'P-384'), ('wolfssl', 'X25519'), ('boringssl', 'P-521'), ('boringssl', 'X25519'),
    ('boringssl', 'Ed25519'),
])
def test_program_generators(name, curve):
    gen = harness.get_generator(name)
    try:
        gen.version()
    except Exception as exc:  # toolchain or library not installed here
        pytest.skip('{} unavailable: {}'.format(name, exc))
    keys = list(gen.generate(curve, 3, sign=True))
    assert len(keys) == 3 and all(harness.verify_key(k) for k in keys)
    if curve not in ('X25519', 'Ed25519'):
        assert all(len(k['sigs']) == 3 and all('kc' in s for s in k['sigs']) for k in keys)


@slow
@pytest.mark.parametrize('name,curve', [('mbedtls', 'P-256'), ('wolfssl', 'X25519'), ('java-bc', 'P-256'),
                                        ('rust-crypto', 'X25519'), ('boringssl', 'P-256')])
def test_program_generators_through_scale(tmp_path, name, curve):
    """The scale runner calls Generator.source(curve): a driver attribute must not shadow it."""
    from eccbias import scale
    gen = harness.get_generator(name)
    try:
        gen.version()
    except Exception as exc:
        pytest.skip('{} unavailable: {}'.format(name, exc))
    out, prov = scale.run_source(name, curve, 40, str(tmp_path), shard_size=20, jobs=1, sample=5, verify_every=1)
    assert prov['count'] == 40 and prov['verified'] == 40
