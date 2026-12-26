"""A1: arbitrary-precision field arithmetic is exact and not fixed-width."""

from transfer_graph.pari_session import session


def test_fp_is_arbitrary_precision():
    pari = session().pari
    # a 300-bit prime, modular inverse checked exactly (would overflow int64)
    p = pari.nextprime(2 ** 300 + 1)
    a = pari.Mod(7, p)
    inv = 1 / a
    assert int(pari.lift(a * inv)) == 1
    assert int(p).bit_length() >= 300


def test_extension_field_ffelt():
    pari = session().pari
    g = pari("ffgen(1009^3, 'a)")
    q = 1009 ** 3
    # defining property of F_q: every element fixed by the q-power Frobenius
    assert g ** q == g
    # g generates the field, so its multiplicative order divides q-1 and is > p
    assert (q - 1) % int(pari.fforder(g)) == 0
    assert int(pari.fforder(g)) > 1009


def test_versions_recorded():
    v = session().versions().as_dict()
    assert v["pari"].startswith("2.")
    assert "cypari2" in v and v["cypari2"] != ""
