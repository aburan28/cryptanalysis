"""Tests for the 2^256 wide layer (cryptanalysis.Wide).

Every answer is checked against Python's own big-integer arithmetic, and the
curve multiples against secp256k1 / P-256 reference points.  Run with:
    cd bindings/python && python3 -m unittest discover -s tests -v
"""

from __future__ import annotations

import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import cryptanalysis as ca

# secp256k1
K1_P = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
K1_N = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
K1_GX = 0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798
K1_GY = 0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8
# P-256
P256_P = 0xFFFFFFFF00000001000000000000000000000000FFFFFFFFFFFFFFFFFFFFFFFF
P256_A = 0xFFFFFFFF00000001000000000000000000000000FFFFFFFFFFFFFFFFFFFFFFFC
P256_B = 0x5AC635D8AA3A93E7B3EBBD55769886BC651D06B0CC53B0F63BCE3C3E27D2604B
P256_N = 0xFFFFFFFF00000000FFFFFFFFFFFFFFFFBCE6FAADA7179E84F3B9CAC2FC632551
P256_GX = 0x6B17D1F2E12C4247F8BCE6E563A440F277037D812DEB33A0F4A13945D898C296
P256_GY = 0x4FE342E2FE1A7F9B8EE7EB4A7C0F9E162BCE33576B315ECECBB6406837BF51F5

# a 128-bit prime with smooth p-1, for Pohlig-Hellman
SMOOTH_P128 = 0xD302D8D87FD531574118980354FB92BB


def ec_add(P, Q, a, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if x1 == x2:
        lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)


def ec_mul(k, P, a, p):
    R = None
    while k:
        if k & 1:
            R = ec_add(R, P, a, p)
        P = ec_add(P, P, a, p)
        k >>= 1
    return R


class WideCurveTests(unittest.TestCase):
    def test_secp256k1_multiple(self):
        with ca.Wide.ec(K1_P, 0, 7, K1_N) as E:
            self.assertEqual(E.p, K1_P)
            self.assertEqual(E.order, K1_N)
            G = (K1_GX, K1_GY)
            self.assertTrue(E.validate(G))
            self.assertIsNone(E.mul(G, K1_N))  # [n]G = O
            for k in (2**255 + 12345, K1_N - 1, 0x1234567DEADBEEF):
                self.assertEqual(E.mul(G, k), ec_mul(k, G, 0, K1_P))
            # group law and inverse
            self.assertIsNone(E.op(E.mul(G, 5), E.inv(E.mul(G, 5))))

    def test_p256_multiple_and_lift(self):
        with ca.Wide.ec(P256_P, P256_A, P256_B, P256_N) as E:
            G = (P256_GX, P256_GY)
            k = 2**200 + 7
            self.assertEqual(E.mul(G, k), ec_mul(k, G, P256_A, P256_P))
            R = E.lift_x(P256_GX)
            self.assertIn(R, (G, (P256_GX, P256_P - P256_GY)))

    def test_interval_solvers(self):
        with ca.Wide.ec(K1_P, 0, 7, K1_N) as E:
            G = (K1_GX, K1_GY)
            lo = 2**255
            width = 1 << 20
            for off in (0, width // 3 + 11, width):
                secret = lo + off
                h = E.mul(G, secret)
                xb, _ = E.bsgs(G, h, lo, width)
                self.assertEqual(xb, secret)
                xk, _ = E.kangaroo(G, h, lo, width, ca.Options(seed=3))
                self.assertEqual(xk, secret)
            # outside the interval
            below = E.mul(G, lo - 1)
            with self.assertRaises(ca.NotFoundError):
                E.bsgs(G, below, lo, width)

    def test_rho_subgroup(self):
        # supersingular y^2 = x^3 + x, p = 3 mod 4, #E = p + 1 = q * cofactor
        p = 0x94AAF57AA186DC269E3764ED6F34F6D5D78D5B841E30EECB3B73BE612171F2DB
        q = 61434260213
        self.assertTrue((p + 1) % q == 0)
        cof = (p + 1) // q
        E = ca.Wide.ec(p, 1, 0, q)
        E.set_order(q, cof)
        G = E.find_generator(seed=9)
        secret = 123456789
        h = E.mul(G, secret)
        x, st = E.rho(G, h, q, ca.Options(seed=5))
        self.assertEqual(x, secret)
        self.assertGreater(st.group_ops, 0)
        E.close()

    def test_256bit_prime_order_refused(self):
        with ca.Wide.ec(K1_P, 0, 7, K1_N) as E:
            G = (K1_GX, K1_GY)
            with self.assertRaises(ca.UnsupportedError):
                E.dlog(G, E.mul(G, 42))


class WideZpTests(unittest.TestCase):
    def test_pohlig_hellman_128bit(self):
        with ca.Wide.zp(SMOOTH_P128) as Z:
            self.assertEqual(Z.order, SMOOTH_P128 - 1)
            g = Z.find_generator(seed=5)
            for secret in (SMOOTH_P128 - 2, 123456789012345678901234567890):
                h = Z.mul(g, secret)
                self.assertEqual(h, pow(g, secret, SMOOTH_P128))
                x, _ = Z.dlog(g, h)
                self.assertEqual(x, secret)

    def test_range_checks(self):
        with ca.Wide.zp(SMOOTH_P128) as Z:
            g = Z.find_generator(seed=1)
            with self.assertRaises(OverflowError):
                Z.mul(g, 1 << 256)
            with self.assertRaises(OverflowError):
                Z.mul(g, -1)


class WideHelperTests(unittest.TestCase):
    def test_is_prime_256(self):
        self.assertTrue(ca.is_prime_256(K1_P))
        self.assertTrue(ca.is_prime_256(2**255 - 19))
        self.assertFalse(ca.is_prime_256(2**256 - 1))
        # psi_13: composite that must not pass
        self.assertFalse(ca.is_prime_256(3317044064679887385961981))


if __name__ == "__main__":
    unittest.main()
