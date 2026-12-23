// Host unit test for the shared device arithmetic: negation-map canonical
// representatives, class well-definedness of the walk and tag consistency.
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
    if (c.binary) p.y = cc_xor(p.y, p.x);
    else p.y = cc_submod(cc_zero(), p.y, c.modulus);
    return p;
}
static int checkCurve(const char *name, CcCurve c)
{
    CcPoint p = c.generator;
    for (int i = 1; i <= 3; ++i) {
        p = cc_point_add(c, p, c.generator);
        CcPoint n = negpt(c, p), rp, rn;
        int fp = cc_point_canon(c, p, &rp), fn = cc_point_canon(c, n, &rn);
        if (!cc_point_eq(rp, rn)) { printf("%s: canon mismatch\n", name); return 1; }
        int consistent = fp != fn;
        if (!consistent) { printf("%s: canon XOR mismatch\n", name); return 1; }
        CcWalk w; w.point = p; w.a = cc_one(); w.b = cc_zero();
        CcWalk mn; mn.point = n; mn.a = cc_negmod(w.a, c.order); mn.b = cc_negmod(w.b, c.order);
        CcWalk s1 = cc_walk_step(c, w), s2 = cc_walk_step(c, mn);
        if (!cc_point_eq(s1.point, s2.point) || !cc_eq(s1.a, s2.a) || !cc_eq(s1.b, s2.b)) {
            printf("%s: walk not a function of the class\n", name); return 1;
        }
        CcPoint rep;
        if (cc_point_canon(c, s1.point, &rep)) { printf("%s: step output not canonical\n", name); return 1; }
        if (!cc_point_eq(rep, s1.point)) { printf("%s: rep mismatch\n", name); return 1; }
    }
    // Tags stay consistent with the point after a step.
    CcWalk w; w.point = c.generator; w.a = cc_one(); w.b = cc_zero();
    w = cc_walk_step(c, w);
    CcPoint lhs = cc_point_mul(c, c.generator, w.a);
    lhs = cc_point_add(c, lhs, cc_point_mul(c, c.target, w.b));
    if (!cc_point_eq(lhs, w.point)) { printf("%s: tag representation mismatch\n", name); return 1; }
    printf("%s ok\n", name);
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
