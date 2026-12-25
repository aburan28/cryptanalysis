// Host unit test for the shared device arithmetic: negation-map canonical
// representatives, equivariant walk semantics, collision normalization, fast
// field arithmetic and end-to-end rho collision solving on both 131-bit curves.
#include "arithmetic.h"
#include <cstdio>
#include <cstdlib>
static CcInteger H(const char *s)
{
    CcInteger r = cc_zero();
    for (const char *p = s; *p; ++p) {
        int d = *p <= '9' ? *p - '0' : (*p | 32) - 'a' + 10;
        for (int i = 4; i > 0; --i) r.v[i] = (r.v[i] << 4) | (r.v[i - 1] >> 28);
        r.v[0] = (r.v[0] << 4) | (cc_u32)d;
    }
    return r;
}
static CcPoint PT(const char *x, const char *y)
{
    CcPoint p;
    p.x = H(x);
    p.y = H(y);
    p.infinity = 0;
    return p;
}
static CcPoint negpt(CcCurve c, CcPoint p)
{
    if (p.infinity) return p;
    if (c.binary) p.y = cc_xor(p.y, p.x);
    else p.y = cc_submod(cc_zero(), p.y, c.modulus);
    return p;
}
static CcInteger mulmod_ref(CcInteger a, CcInteger b, CcInteger n)
{
    CcInteger r = cc_zero();
    for (int i = 0; i < 131; ++i) {
        if ((b.v[i / 32] >> (i % 32)) & 1u) r = cc_addmod(r, a, n);
        a = cc_addmod(a, a, n);
    }
    return r;
}
static CcInteger gf_mul_ref(CcInteger a, CcInteger b, CcInteger polynomial)
{
    CcInteger r = cc_zero();
    for (int i = 0; i < 131; ++i) {
        if ((b.v[i / 32] >> (i % 32)) & 1u) r = cc_xor(r, a);
        a = cc_gf_shift(a, polynomial);
    }
    return r;
}
static int checkFields(const char *name, CcCurve c)
{
    CcInteger step = H("0123456789ABCDEF0123456789ABCDEF01");
    CcInteger a = c.binary ? cc_xor(c.generator.x, step)
                           : cc_xor(c.generator.x, cc_one());
    CcInteger b = c.binary ? cc_xor(c.target.x, step)
                           : cc_addmod(c.target.x, step, c.modulus);
    for (int i = 0; i < 12; ++i) {
        CcInteger got = c.binary ? cc_gf_mul(a, b, c.modulus)
                                 : cc_mulmod(a, b, c.modulus);
        CcInteger ref = c.binary ? gf_mul_ref(a, b, c.modulus)
                                 : mulmod_ref(a, b, c.modulus);
        if (!cc_eq(got, ref)) { printf("%s: field multiply mismatch\n", name); return 1; }
        if (!cc_is_zero(a)) {
            CcInteger inv = c.binary ? cc_gf_inv(a, c.modulus)
                                     : cc_invmod(a, c.modulus);
            CcInteger one = c.binary ? cc_gf_mul(a, inv, c.modulus)
                                     : cc_mulmod(a, inv, c.modulus);
            if (!cc_eq(one, cc_one())) { printf("%s: field inverse mismatch\n", name); return 1; }
        }
        if (c.binary) {
            a = cc_xor(a, step);
            b = cc_xor(b, cc_shl(step));
        } else {
            a = cc_addmod(a, step, c.modulus);
            b = cc_addmod(b, step, c.modulus);
        }
    }
    return 0;
}
static int checkCurve(const char *name, CcCurve c)
{
    if (checkFields(name, c)) return 1;
    // Integer inversion is also used on the scalar order by host solving.
    {
        CcInteger v = cc_addmod(c.generator.x, cc_one(), c.order);
        CcInteger step = H("0123456789ABCDEF");
        for (int i = 0; i < 6; ++i) {
            CcInteger inv = cc_invmod(v, c.order);
            if (!cc_eq(cc_mulmod(v, inv, c.order), cc_one())) {
                printf("%s: order inverse mismatch\n", name); return 1;
            }
            v = cc_addmod(v, step, c.order);
        }
    }
    CcPoint p = c.generator;
    CcInteger scalar = cc_one();
    for (int i = 1; i <= 3; ++i) {
        p = cc_point_add(c, p, c.generator);
        scalar = cc_addmod(scalar, cc_one(), c.order);
        CcPoint n = negpt(c, p), rp, rn;
        int fp = cc_point_canon(c, p, &rp), fn = cc_point_canon(c, n, &rn);
        if (!cc_point_eq(rp, rn)) { printf("%s: canon mismatch\n", name); return 1; }
        if (fp == fn) { printf("%s: canon sign mismatch\n", name); return 1; }
        CcWalk w; w.point = p; w.a = scalar; w.b = cc_zero();
        CcWalk wn; wn.point = n; wn.a = cc_negmod(w.a, c.order);
        wn.b = cc_negmod(w.b, c.order);
        CcWalk cw = cc_walk_canon(c, w), cwn = cc_walk_canon(c, wn);
        if (!cc_point_eq(cw.point, cwn.point) || !cc_eq(cw.a, cwn.a) ||
            !cc_eq(cw.b, cwn.b)) {
            printf("%s: canonical tag pair mismatch\n", name); return 1;
        }
        // Both orientations keep tags consistent with the represented point.
        CcWalk s1 = cc_walk_step(c, w), s2 = cc_walk_step(c, wn);
        for (int which = 0; which < 2; ++which) {
            CcWalk s = which == 0 ? s1 : s2;
            CcPoint lhs = cc_point_mul(c, c.generator, s.a);
            lhs = cc_point_add(c, lhs, cc_point_mul(c, c.target, s.b));
            if (!cc_point_eq(lhs, s.point)) {
                printf("%s: tag representation mismatch\n", name); return 1;
            }
        }
        if (!cc_point_same_class(s1.point, negpt(c, s1.point)) ||
            !cc_point_same_class(s2.point, negpt(c, s2.point))) {
            printf("%s: same-class test failed\n", name); return 1;
        }
    }
    // A canonicalising additive walk creates 2-cycles; keep the state oriented
    // and verify that the first steps do not revisit a sign class.
    {
        CcWalk q;
        q.point = c.generator;
        q.a = cc_one();
        q.b = cc_zero();
        CcPoint seen[8];
        for (int i = 0; i < 8; ++i) {
            for (int j = 0; j < i; ++j)
                if (cc_point_same_class(seen[j], q.point)) {
                    printf("%s: walk entered a short sign-class cycle\n", name); return 1;
                }
            seen[i] = q.point;
            q = cc_walk_step(c, q);
        }
    }
    // Infinity must leave infinity instead of selecting the doubling bucket.
    CcWalk inf;
    inf.point = cc_infinity();
    inf.a = cc_zero();
    inf.b = cc_zero();
    CcWalk out = cc_walk_step(c, inf);
    if (out.point.infinity) { printf("%s: infinity absorbed\n", name); return 1; }

    // Shared-inversion point updates must match independent additions, including
    // the doubling and handled-without-inversion cases.
    {
        CcPoint p1 = c.generator;
        CcPoint p2 = cc_point_add(c, c.generator, c.generator);
        for (int i = 0; i < 6; ++i) {
            CcPoint q1, q2, e1, e2;
            if (i == 0) { q1 = c.generator; q2 = c.target; }
            else if (i == 1) { q1 = p1; q2 = p2; }
            else if (i == 2) { q1 = cc_infinity(); q2 = c.generator; }
            else if (i == 3) { q1 = p1; q2 = negpt(c, p1); }
            else if (i == 4) { q1 = c.target; q2 = c.target; }
            else { q1 = p2; q2 = p1; }
            CcPointPending a = cc_point_add_prep(c, p1, q1);
            CcPointPending b = cc_point_add_prep(c, p2, q2);
            cc_point_add_pair(c, &a, &b, &e1, &e2);
            CcPoint r1 = cc_point_add(c, p1, q1);
            CcPoint r2 = cc_point_add(c, p2, q2);
            if (!cc_point_eq(e1, r1) || !cc_point_eq(e2, r2)) {
                printf("%s: paired point add mismatch\n", name); return 1;
            }
            p1 = r1; p2 = r2;
        }
    }

    // Batched Floyd advance must produce exactly the same walk states as three
    // sequential steps.
    {
        CcRho r{};
        r.tortoise.point = c.generator;
        r.tortoise.a = cc_one();
        r.tortoise.b = cc_zero();
        r.hare = r.tortoise;
        for (int it = 0; it < 16; ++it) {
            CcRho expected = r;
            expected.tortoise = cc_walk_step(c, expected.tortoise);
            expected.hare = cc_walk_step(c, cc_walk_step(c, expected.hare));
            CcRho got = cc_rho_advance(c, r, 1);
            if (got.tortoise.point.infinity != expected.tortoise.point.infinity ||
                !cc_point_eq(got.tortoise.point, expected.tortoise.point) ||
                !cc_eq(got.tortoise.a, expected.tortoise.a) ||
                !cc_eq(got.tortoise.b, expected.tortoise.b) ||
                !cc_point_eq(got.hare.point, expected.hare.point) ||
                !cc_eq(got.hare.a, expected.hare.a) ||
                !cc_eq(got.hare.b, expected.hare.b)) {
                printf("%s: batched rho walk mismatch\n", name); return 1;
            }
            r = got;
            if (r.collision) break;
        }
    }

    // End-to-end collision solve with Q = -G.  The scalar walk lives in a
    // small window, so Floyd collides well within the published fixture budget.
    CcCurve fixture = c;
    fixture.target = negpt(c, c.generator);
    CcRho r{};
    r.tortoise.point = fixture.generator;
    r.tortoise.a = cc_one();
    r.tortoise.b = cc_zero();
    r.hare = r.tortoise;
    for (int i = 0; i < 4096 && !r.collision; ++i)
        r = cc_rho_advance(fixture, r, 1);
    if (!r.collision || !cc_point_eq(r.tortoise.point, r.hare.point)) {
        printf("%s: rho did not produce a normalized collision\n", name); return 1;
    }
    CcInteger num = cc_submod(r.tortoise.a, r.hare.a, fixture.order);
    CcInteger den = cc_submod(r.hare.b, r.tortoise.b, fixture.order);
    if (cc_is_zero(den)) { printf("%s: sterile rho collision\n", name); return 1; }
    CcInteger inv = cc_invmod(den, fixture.order);
    CcInteger k = cc_mulmod(num, inv, fixture.order);
    CcInteger expected = cc_sub(fixture.order, cc_one());
    if (!cc_eq(k, expected)) {
        printf("%s: rho recovered wrong scalar\n", name); return 1;
    }
    printf("%s ok (rho %u iterations)\n", name, r.iterations_lo);
    return 0;
}
int main()
{
    CcCurve p{}; p.binary = 0;
    p.modulus = H("048E1D43F293469E33194C43186B3ABC0B");
    p.a = H("041CB121CE2B31F608A76FC8F23D73CB66");
    p.b = H("02F74F717E8DEC90991E5EA9B2FF03DA58");
    p.order = H("048E1D43F293469E317F7ED728F6B8E6F1");
    p.generator = PT("03DF84A96B5688EF574FA91A32E197198A", "014721161917A44FB7B4626F36F0942E71");
    p.target = PT("03AA6F004FC62E2DA1ED0BFB62C3FFB568", "009C21C284BA8A445BB2701BF55E3A67ED");
    if (checkCurve("ECCp-131", p)) return 1;
    CcCurve b{}; b.binary = 1;
    b.modulus = cc_zero(); // z^131 + z^13 + z^2 + z + 1
    b.modulus.v[4] = 1u << 3;
    b.modulus.v[0] = (1u << 13) | (1u << 2) | (1u << 1) | 1u;
    b.a = H("07EBCB7EECC296A1C4A1A14F2C9E44352E");
    b.b = H("00610B0A57C73649AD0093BDD622A61D81");
    b.order = H("0400000000000000026ABB991FE311FE83");
    b.generator = PT("00439CBC8DC73AA981030D5BC57B331663", "014904C07D4F25A16C2DE036D60B762BD4");
    b.target = PT("0602339C5DB0E9C694AC8908528C51C440", "04F7B99169FA1A0F2737813742B1588CB8");
    if (checkCurve("ECC2-131", b)) return 1;
    return 0;
}
