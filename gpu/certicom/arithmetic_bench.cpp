// Host benchmark for the shared Certicom walk arithmetic.
#include "arithmetic.h"
#include <chrono>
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
static CcCurve primeCurve()
{
    CcCurve c{};
    c.binary = 0;
    c.modulus = H("048E1D43F293469E33194C43186B3ABC0B");
    c.a = H("041CB121CE2B31F608A76FC8F23D73CB66");
    c.b = H("02F74F717E8DEC90991E5EA9B2FF03DA58");
    c.order = H("048E1D43F293469E317F7ED728F6B8E6F1");
    c.generator = PT("03DF84A96B5688EF574FA91A32E197198A", "014721161917A44FB7B4626F36F0942E71");
    c.target = PT("03AA6F004FC62E2DA1ED0BFB62C3FFB568", "009C21C284BA8A445BB2701BF55E3A67ED");
    return c;
}
static CcCurve binaryCurve()
{
    CcCurve c{};
    c.binary = 1;
    c.modulus.v[4] = 1u << 3;
    c.modulus.v[0] = (1u << 13) | (1u << 2) | (1u << 1) | 1u;
    c.a = H("07EBCB7EECC296A1C4A1A14F2C9E44352E");
    c.b = H("00610B0A57C73649AD0093BDD622A61D81");
    c.order = H("0400000000000000026ABB991FE311FE83");
    c.generator = PT("00439CBC8DC73AA981030D5BC57B331663", "014904C07D4F25A16C2DE036D60B762BD4");
    c.target = PT("0602339C5DB0E9C694AC8908528C51C440", "04F7B99169FA1A0F2737813742B1588CB8");
    return c;
}
static void bench(const char *name, CcCurve c, int n)
{
    CcWalk w;
    w.point = c.generator;
    w.a = cc_one();
    w.b = cc_zero();
    auto t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < n; ++i) w = cc_walk_step(c, w);
    auto t1 = std::chrono::steady_clock::now();
    double s = std::chrono::duration<double>(t1 - t0).count();
    printf("%s walk n=%d wall_s=%.6f us_per_step=%.3f steps_per_s=%.1f\n",
           name, n, s, s * 1e6 / n, n / s);
    CcRho r{};
    r.tortoise.point = c.generator;
    r.tortoise.a = cc_one();
    r.tortoise.b = cc_zero();
    r.hare = r.tortoise;
    auto t2 = std::chrono::steady_clock::now();
    for (int i = 0; i < n; ++i) {
        if (r.collision) r.collision = 0;
        r = cc_rho_advance(c, r, 1);
    }
    auto t3 = std::chrono::steady_clock::now();
    double rs = std::chrono::duration<double>(t3 - t2).count();
    printf("%s rho  n=%d wall_s=%.6f us_per_iter=%.3f iters_per_s=%.1f\n",
           name, n, rs, rs * 1e6 / n, n / rs);
    (void)w;
}
int main(int argc, char **argv)
{
    int n = argc > 1 ? atoi(argv[1]) : 20000;
    if (n <= 0) return 2;
    bench("ECCp-131", primeCurve(), n);
    bench("ECC2-131", binaryCurve(), n);
    return 0;
}
