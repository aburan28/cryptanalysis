# Is the standard step (DUP)/(M) EQUIVARIANT under row sign flips of the domain?
# true start V (curve 1, period tau), true codomain V' at tau/2 (direct). Flip domain row al0,
# recompute V'' via (DUP)/(M) with the SAME anchor recipe, compare V''/V' entrywise:
#   if the ratio is constant (+-1) within each row  -> equivariant (row signs are a harmless gauge).
exec(open("rowflip_many.py").read().split("# many more relation")[0])
tau2 = tau/2
def th_at(al, b4, tt, N=11):
    a = np.array([(al>>i)&1 for i in range(4)], float)/2
    b = np.array(b4, float)/2
    grid = np.array(list(it.product(range(-N,N+1), repeat=4)), dtype=float)
    Qg = np.einsum('ni,ij,nj->n', grid, tt, grid)
    w = tt @ a; c0 = a @ (tt @ a)
    q = Qg + 2.0*(grid @ w) + c0
    return np.sum(np.exp(2j*np.pi*(grid @ b + a @ b)) * np.exp(1j*np.pi*q))
Vp_true = {(al, k4): th_at(al, digs(k4), tau2) for al in range(16) for k4 in range(256) if all(((k4//(4**k))%4) in (0,1) for k in range(4))}
def liftV(Vd):   # expand base (digits 0/1) values to all lifts
    out = {}
    for (al, k4), v in Vd.items():
        d = digs(k4)
        for kk in range(16):
            out[(al, enc([(d[dd] + 2*((kk>>dd)&1)) % 4 for dd in range(4)]))] = v*((-1)**bin(al & kk).count('1'))
    return out
VpL = liftV(Vp_true)
def step_from(Vbase):          # Vbase: dict (al,k4 base) -> value  (domain level-(2,2), base digits)
    VL = liftV(Vbase)
    a = {e: VL[(e, 0)] for e in range(16)}
    out = {}
    for al in range(16):
        for bp in range(16):
            k4bp = enc([(bp>>i)&1 for i in range(4)])
            # (DUP)
            rhs = sum(((-1)**(bin(bp & (al ^ e)).count('1') % 2))*a[e]*a[al ^ e] for e in range(16))
            # (M)
            M = sum(VL[(al ^ e, k4bp)]*VL[(e, k4bp)] for e in range(16))
            if abs(rhs) > 1e-9*max(abs(x) for x in a.values())**2:
                anchor = np.sqrt(rhs)            # principal root for V'[al,0]^2
                if bp == 0: out[(al,0)] = anchor
                else: out[(al,k4bp)] = M/anchor
            else:
                out[(al,k4bp)] = 0 if abs(M) < 1e-9 else M/1.0
    return out
Vp_step = step_from({(al,k4): V[al][tuple(digs(k4))] for al in range(16) for k4 in range(256) if all(((k4//(4**k))%4) in (0,1) for k in range(4))})
# compare step output with truth (up to per-row sign): ratio per row should be constant
print("step from TRUE domain vs direct codomain: per-row ratio spread")
ok = True
for al in range(16):
    rats = [Vp_step[(al,k4)]/VpL[(al,k4)] for k4 in range(256) if abs(VpL[(al,k4)]) > 1e-9 and (al,k4) in Vp_step]
    if rats:
        r0 = rats[0]; spread = max(abs(r/r0 - 1) for r in rats)
        if spread > 1e-6: ok = False
print("  all rows constant-ratio:", ok)
# now flip domain row 0 and 7 and re-step
for al0 in (0, 7, 12):
    Vbase = {(al,k4): V[al][tuple(digs(k4))] for al in range(16) for k4 in range(256) if all(((k4//(4**k))%4) in (0,1) for k in range(4))}
    for k4 in list(Vbase):
        if k4[0] == al0: Vbase[k4] = -Vbase[k4]
    Vp_fake = step_from(Vbase)
    equiv = True; detail = []
    for al in range(16):
        rats = [Vp_fake[(al,k4)]/VpL[(al,k4)] for k4 in range(256) if abs(VpL[(al,k4)]) > 1e-9 and (al,k4) in Vp_fake]
        if rats:
            r0 = rats[0]
            sp = max(abs(r/r0 - 1) for r in rats)
            if sp > 1e-6: equiv = False
            detail.append("%+.0f" % np.real(r0/abs(r0)) if abs(np.imag(r0)) < 1e-6 else "?")
    print("domain row flip al0=%2d -> codomain rows constant-ratio: %s ; row signs: %s" % (al0, equiv, "".join(detail)))
print("---- debug row al=0 and al=1: step vs direct ratios")
for al in (0, 1):
    for k4 in [enc([(bp>>i)&1 for i in range(4)]) for bp in (0, 1, 2, 3, 5, 9)]:
        s = Vp_step.get((al, k4)); d = VpL.get((al, k4))
        if s is not None and d is not None and abs(d) > 1e-12:
            print("  al=%d k4=%3d step=%.5f%+.5fi direct=%.5f%+.5fi ratio=%.4f%+.4fi" % (al, k4, s.real, s.imag, d.real, d.imag, (s/d).real, (s/d).imag))
