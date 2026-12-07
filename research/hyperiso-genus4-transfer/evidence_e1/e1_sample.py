# e1_sample.py -- sample random genus-4 curves over F_q and compute their Weil polynomials.
#   sage -python e1_sample.py --q 5 --mode trig --n 3000 --seed 1 --out samples_q5_trig_s1.json
#   sage -python e1_sample.py --q 5 --mode hyp  --n 3000 --seed 1 --out samples_q5_hyp_s1.json
# mode trig: random cubic C on the cone xy + t^2 = 0 (vertex not on C), smooth complete intersection required.
# mode hyp : y^2 = f(x), f monic squarefree of degree 9.
import argparse, json, time, sys, numpy as np
from e1_lib import *
from e1_curves import *

ap = argparse.ArgumentParser()
ap.add_argument('--q', type=int, required=True)
ap.add_argument('--mode', choices=['trig', 'hyp', 'smooth'], required=True)
ap.add_argument('--n', type=int, required=True)
ap.add_argument('--seed', type=int, default=1)
ap.add_argument('--out', required=True)
ap.add_argument('--uniform', action='store_true', help='hyp only: 1/r rejection sampling (uniform over isomorphism classes)')
args = ap.parse_args()
q, mode, N, seed = args.q, args.mode, args.n, args.seed

log = open(args.out.replace('.json', '.log'), 'w')
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); log.write(s + '\n'); log.flush()

cv = Curves(q); SUBS = {'trig': SUB_CONE, 'smooth': SUB_SMOOTH}
rng = np.random.default_rng(7919 * q + 101 * seed + {'trig': 0, 'hyp': 1, 'smooth': 2}[mode])
tfs = {i: TabField(q, i) for i in range(1, 5)}
P("[sample] q=%d mode=%s n=%d seed=%d" % (q, mode, N, seed))
T0 = time.time(); curves = []
n_sing = 0; n_sing_checked = 0; n_sing_weil_ok = 0; n_bad = 0
while len(curves) < N:
    if mode in ('trig', 'smooth'):
        if mode == 'trig':
            C, co = cv.random_cubic(rng); smooth_test = cv.is_smooth_on_cone
        else:
            C, co = cv.random_cubic_free(rng); smooth_test = cv.is_smooth_on_smooth_quadric
        if not smooth_test(C):
            n_sing += 1
            if n_sing_checked < 100:          # informational: would the Weil consistency test alone catch it?
                n_sing_checked += 1
                Ct = Curves.terms(co)
                try:
                    cnt = [count_quadric_cubic(tfs[i], Ct, SUBS[mode]) for i in range(1, 5)]
                    e = weil_from_counts(q, cnt); chk = weil_checks(q, e)
                    n_sing_weil_ok += int(chk['bounds_S'] and chk['all_roots_abs_sqrt_q'])
                except Exception:
                    pass
            continue
        Ct = Curves.terms(co)
        try:
            cnt = [count_quadric_cubic(tfs[i], Ct, SUBS[mode]) for i in range(1, 5)]
            e = weil_from_counts(q, cnt)
        except Exception as ex:
            n_bad += 1; P("[sample] arithmetic failure on a smooth curve:", repr(ex)); continue
    else:
        f, co, r = cv.random_hyp(rng, uniform=args.uniform)
        cnt = [count_hyperelliptic(tfs[i], co) for i in range(1, 5)]
        e = weil_from_counts(q, cnt)
    chk = weil_checks(q, e)
    ok = chk['bounds_S'] and chk['all_roots_abs_sqrt_q']
    if not ok:
        n_bad += 1
    rec = {'coefs': [int(c) for c in co], 'counts': [int(c) for c in cnt], 'e': [int(v) for v in e],
           'ok': bool(ok), 'reducible': bool(chk['reducible'])}
    if mode == 'hyp':
        rec['r'] = int(r)
    curves.append(rec)
    if len(curves) % 500 == 0:
        P("[sample] %d/%d done, %.1fs elapsed, %d singular rejected" % (len(curves), N, time.time() - T0, n_sing))
dt = time.time() - T0
res = {'q': q, 'mode': mode, 'seed': seed, 'n': len(curves), 'curves': curves, 'uniform': bool(args.uniform),
       'n_singular_rejected': n_sing, 'n_weil_inconsistent': n_bad,
       'singular_weil_consistent_of_checked': [n_sing_weil_ok, n_sing_checked] if mode in ('trig', 'smooth') else None,
       'time_s': dt}
json.dump(res, open(args.out, 'w'))
P("[sample] done: %d curves, %d singular rejected, %d Weil-inconsistent, %.1fs total (%.1f ms/curve)" % (
    len(curves), n_sing, n_bad, dt, 1000 * dt / max(1, len(curves))))
log.close()
