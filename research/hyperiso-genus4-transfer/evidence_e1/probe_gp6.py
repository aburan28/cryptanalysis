from sage.libs.pari import pari
pari.allocatemem(1<<28)
for s in ["ffinit(9, 'a)", "ffinit(9,'a')", "ffinit(9,'a)", "ffgen(9,'a)", "ffinit(25,'a)", "ffinit(625,'a)", "ffinit(5764801,'a)"]:
    try:
        print(repr(s), "->", pari(s))
    except Exception as e:
        print(repr(s), "ERR", str(e)[:80])
