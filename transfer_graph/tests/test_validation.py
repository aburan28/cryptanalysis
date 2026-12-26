"""M1 end-to-end validation against PARI (landmark cross-checks, section 8/9)."""

from transfer_graph import validate_m1


def test_validate_prime_small():
    rep = validate_m1.validate_prime(101, 3, 7, sample=250)
    assert rep.layer1_ok
    assert rep.all_l_e_divides
    # real split Jacobians are found at this p and every one is in the filter
    assert rep.real_splits_found > 0
    assert rep.real_splits_all_in_filter


def test_split_detection():
    from transfer_graph.pari_session import session
    from transfer_graph.validate_m1 import _split_into_elliptic
    pari = session().pari
    p = 101
    # construct L_C = [1,-5,101]*[1,3,101] and confirm the split is recovered
    from transfer_graph import lpoly
    l_c = lpoly.poly_mul([1, -5, p], [1, 3, p])
    assert _split_into_elliptic(pari, l_c, p) == (-3, 5)
