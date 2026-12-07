# e1_analyze.py -- statistics of the samples; writes analysis.json and analysis_tables.md
#   sage -python e1_analyze.py
# Populations per q:
#   H  hyperelliptic curves, uniform over F_q-isomorphism classes (1/r rejection sampling)   [samplesu_*_hyp]
#   T  non-hyperelliptic, quadric CONE normal form (LMFDB 'trigonal' type)                   [samples_*_trig]
#   S  non-hyperelliptic, smooth quadric xy - zt = 0 (LMFDB 'generic' type), supplementary    [samples_*_smooth]
#   M  hyperelliptic curves sampled by plain random models (weight prop. to #rational Weierstrass points),
#      used only to demonstrate the calibration bias of naive model sampling                  [samples_*_hyp]
# Primary sample (as requested): seeds 1-3 x 1000 = 3000 per population.  Secondary: seeds 1-10 (10000; S: seeds 1-5, 5000).
# Reference rate r = sum_w p(w)^2 of the hyperelliptic class distribution p: exact from LMFDB hyp_count (q = 5);
# estimated from an independent uniform hyperelliptic sample of 30000 (q = 5, 7).
import json, glob, math, sys, time
import numpy as np
from collections import Counter
from e1_lib import load_lmfdb_g4

TSV = '/Volumes/SSD990/llm/tmp/opencode/hyperiso/avfq_smallq.tsv'
PRIMARY = [1, 2, 3]; SECONDARY = list(range(1, 11)); AUX = [11, 12]
out = {}

def load(prefix, q, mode, seeds):
    es = []; red = []; n = 0; nsing = 0; nbad = 0
    import os
    for s in seeds:
        fn = '%sq%d_%s_s%d.json' % (prefix, q, mode, s)
        if not os.path.exists(fn):
            continue
        d = json.load(open(fn))
        n += d['n']; nsing += d['n_singular_rejected']; nbad += d['n_weil_inconsistent']
        for c in d['curves']:
            es.append(tuple(c['e'])); red.append(c['reducible'])
    return es, np.array(red, dtype=bool), {'n': n, 'singular_rejected': nsing, 'weil_inconsistent': nbad}

def pairs(es):
    c = Counter(es); return int(sum(v * (v - 1) // 2 for v in c.values()))
def cross(a, b):
    cb = Counter(b); return int(sum(cb[e] for e in a))
def with_partner(a, b):
    cb = Counter(b); return sum(1 for e in a if cb[e] > 0) / len(a)
def row(O, E):
    sig = math.sqrt(E)
    return O, E, O / E, sig / E, (O - E) / sig
def to_ids(es):
    uniq = sorted(set(es)); m = {e: i for i, e in enumerate(uniq)}
    return np.array([m[e] for e in es], dtype=np.int64)
def pairs_ids(v):
    c = np.bincount(v); return int((c * (c - 1) // 2).sum())
def two_sample_chi2(a, b):
    from scipy.stats import chi2 as chi2dist
    lo = min(min(a), min(b)); hi = max(max(a), max(b))
    ha = np.histogram(a, np.arange(lo, hi + 2))[0]; hb = np.histogram(b, np.arange(lo, hi + 2))[0]
    tot = ha + hb; m = tot > 0; na, nb = ha.sum(), hb.sum(); n = na + nb
    stat = ((ha[m] - tot[m] * na / n) ** 2 / (tot[m] * na / n)).sum() + ((hb[m] - tot[m] * nb / n) ** 2 / (tot[m] * nb / n)).sum()
    return float(stat), int(m.sum()) - 1, float(chi2dist.sf(stat, int(m.sum()) - 1))
def simulate(p, sizes, B, rng):
    K = len(p); res = {}
    for b in range(B):
        cnt = [np.bincount(rng.choice(K, size=N, p=p), minlength=K) for N in sizes]
        r = {}
        names = list(sizes.keys())
        for i, a in enumerate(names):
            for c in names[i:]:
                r['%s-%s' % (a, c)] = int((cnt[i] * cnt[names.index(c)]).sum()) if a != c else int((cnt[i] * (cnt[i] - 1) // 2).sum())
        for a in names: r['dist_' + a] = int((cnt[names.index(a)] > 0).sum())
        for a in names:
            if a != 'H': r['partner_' + a] = float((cnt[names.index(a)][cnt[0] > 0]).sum() / sizes[a])
        for k, v in r.items(): res.setdefault(k, []).append(v)
    return res

md = []
def M(s=''):
    md.append(s); print(s)

for q in (5, 7):
    M(); M('## q = %d' % q)
    HP, redHP, mHP = load('samplesu_', q, 'hyp', PRIMARY); TP, redTP, mTP = load('samples_', q, 'trig', PRIMARY)
    SP, redSP, mSP = load('samples_', q, 'smooth', PRIMARY)
    HS, redHS, _ = load('samplesu_', q, 'hyp', SECONDARY); TS, redTS, _ = load('samples_', q, 'trig', SECONDARY)
    SS, redSS, _ = load('samples_', q, 'smooth', SECONDARY)
    aux, redaux, _ = load('samplesu_', q, 'hyp', AUX)
    MP, _, _ = load('samples_', q, 'hyp', PRIMARY); MS, _, _ = load('samples_', q, 'hyp', SECONDARY); maux, _, _ = load('samples_', q, 'hyp', AUX)
    M('samples: H (uniform hyperelliptic) %d primary / %d secondary / %d aux; T (cone) %d / %d (singular rejected %d, Weil-inconsistent %d); '
      'S (smooth quadric) %d / %d (singular rejected %d); Weil-inconsistent H: %d' % (
          len(HP), len(HS), len(aux), len(TP), len(TS), mTP['singular_rejected'], mTP['weil_inconsistent'],
          len(SP), len(SS), mSP['singular_rejected'], mHP['weil_inconsistent']))
    lmf = load_lmfdb_g4(TSV, q) if q == 5 else []
    R = {}
    h = np.array([r['hyp'] for r in lmf], dtype=np.int64) if lmf else None
    refs = []
    if lmf:
        H = int(h.sum()); K = len(h); S2 = int((h ** 2).sum()); S2m = int((h * (h - 1)).sum())
        r_wr = S2 / H ** 2; r_wor = S2m / (H * (H - 1))
        R['lmfdb'] = dict(classes=K, classes_hyp_pos=int((h > 0).sum()), H=H, S2=S2, r_wr=r_wr, r_wor=r_wor, max_h=int(h.max()))
        M('LMFDB (g=4,q=%d): %d isogeny classes, %d with hyp_count>0, H = %d hyperelliptic curves, largest class %d, sum h^2 = %d' % (
            q, K, R['lmfdb']['classes_hyp_pos'], H, R['lmfdb']['max_h'], S2))
        M('r_LMFDB = sum h(w)^2/H^2 = %.4e (sampling with replacement) ; sum h(h-1)/(H(H-1)) = %.4e (without replacement)' % (r_wr, r_wor))
        refs.append(('LMFDB r (uniform over hyperelliptic isomorphism classes)', r_wr))
        hmap = {r['e']: r['hyp'] for r in lmf}; smap = {r['e']: r['simple'] for r in lmf}
    # reference rate from independent uniform hyperelliptic sample
    Oaux = pairs(aux); naux = len(aux); r_aux = 2 * Oaux / (naux * (naux - 1))
    rng = np.random.default_rng(4242 + q); aids = to_ids(aux)
    boot = [2 * pairs_ids(aids[rng.integers(0, naux, size=naux)]) / (naux * (naux - 1)) for _ in range(200)]
    r_aux_sd = float(np.std(boot))
    refs.append(('auxiliary uniform hyperelliptic sample, r_hat', r_aux))
    Om = pairs(maux); nm = len(maux); r_model = 2 * Om / (nm * (nm - 1))
    M('auxiliary samples (30000 curves): uniform hyperelliptic: %d pairs, r_hat = %.4e (bootstrap sd %.1e, %.1f%%); plain model-sampled hyperelliptic: %d pairs, r_hat = %.4e' % (
        Oaux, r_aux, r_aux_sd, 100 * r_aux_sd / r_aux, Om, r_model))
    if lmf:
        M('   calibration: r_hat(uniform hyperelliptic sample) / r_LMFDB = %.4f ; r_hat(plain model-sampled) / r_LMFDB = %.4f' % (r_aux / r_wr, r_model / r_wr))
        R['calibration'] = dict(r_uniform_over_lmfdb=r_aux / r_wr, r_model_over_lmfdb=r_model / r_wr)
    R['aux'] = dict(n=naux, pairs=Oaux, r_aux=r_aux, r_aux_sd=r_aux_sd, r_model=r_model, pairs_model=Om)
    for tag, HPt, TPt, SPt, MPt in (('primary', HP, TP, SP, MP), ('secondary', HS, TS, SS, MS)):
        Nh, Nt, Ns = len(HPt), len(TPt), len(SPt)
        ctrl = aux[:Nh]
        S = dict(Nh=Nh, Nt=Nt, Ns=Ns, Nctrl=len(ctrl))
        S['O_hh'] = pairs(HPt); S['O_tt'] = pairs(TPt); S['O_ss'] = pairs(SPt); S['O_ht'] = cross(HPt, TPt); S['O_hs'] = cross(HPt, SPt)
        S['O_hc'] = cross(HPt, ctrl); S['O_cc'] = pairs(ctrl); S['O_ts'] = cross(TPt, SPt)
        S['O_mm'] = pairs(MPt)
        S['dist_h'] = len(set(HPt)); S['dist_t'] = len(set(TPt)); S['dist_s'] = len(set(SPt)); S['dist_c'] = len(set(ctrl)); S['dist_m'] = len(set(MPt))
        S['partner_t'] = with_partner(TPt, HPt); S['partner_s'] = with_partner(SPt, HPt); S['partner_c'] = with_partner(ctrl, HPt)
        S['red_t'] = float(redTP.mean()) if tag == 'primary' else float(redTS.mean()); S['red_s'] = float(redSP.mean()) if tag == 'primary' else float(redSS.mean())
        S['red_h'] = float(redHP.mean()) if tag == 'primary' else float(redHS.mean()); S['red_c'] = float(redaux[:Nh].mean())
        M(); M('### %s sample: N_H = %d, N_T = %d, N_S = %d; independent uniform hyperelliptic control of size %d' % (tag, Nh, Nt, Ns, len(ctrl)))
        M('observed pairs: H-H %d, T-T %d, S-S %d, H-T %d, H-S %d, T-S %d, M-M %d (plain model-sampled H) | control: ctrl-ctrl %d, H-ctrl %d' % (
            S['O_hh'], S['O_tt'], S['O_ss'], S['O_ht'], S['O_hs'], S['O_ts'], S['O_mm'], S['O_cc'], S['O_hc']))
        M('collision rates: H-H %.3e, T-T %.3e, S-S %.3e, H-T %.3e, H-S %.3e, T-S %.3e, M-M %.3e | ctrl-ctrl %.3e, H-ctrl %.3e' % (
            2 * S['O_hh'] / (Nh * (Nh - 1)), 2 * S['O_tt'] / (Nt * (Nt - 1)), 2 * S['O_ss'] / (Ns * (Ns - 1)), S['O_ht'] / (Nh * Nt), S['O_hs'] / (Nh * Ns),
            S['O_ts'] / (Nt * Ns), 2 * S['O_mm'] / (Nh * (Nh - 1)), 2 * S['O_cc'] / (Nh * (Nh - 1)), S['O_hc'] / (Nh * Nh)))
        M('distinct classes: H %d, T %d, S %d, control %d, M %d' % (S['dist_h'], S['dist_t'], S['dist_s'], S['dist_c'], S['dist_m']))
        M('(e) fraction of samples whose class contains >=1 H sample: T %.4f, S %.4f, control %.4f' % (S['partner_t'], S['partner_s'], S['partner_c']))
        M('(f) fraction in non-simple (reducible Weil polynomial) classes: H %.4f, T %.4f, S %.4f, control %.4f' % (S['red_h'], S['red_t'], S['red_s'], S['red_c']))
        if lmf:
            for nm, arr in (('T', TPt), ('S', SPt), ('H', HPt)):
                n0 = sum(1 for e in arr if e in hmap and hmap[e] == 0); nmiss = sum(1 for e in arr if e not in hmap)
                S['support_' + nm] = dict(in_h0=n0, not_in_lmfdb=nmiss, n=len(arr))
                M('support test (%s): samples in LMFDB classes with hyp_count = 0: %d/%d (%.3f); not in LMFDB at all: %d' % (nm, n0, len(arr), n0 / len(arr), nmiss))
            S['red_lmfdb_hyp_weighted'] = float(np.mean([not smap[r['e']] for r in lmf for _ in range(r['hyp'])])) if sum(h) < 3e6 else None
            S['red_lmfdb_classes_hpos'] = float(np.mean([not r['simple'] for r in lmf if r['hyp'] > 0]))
            M('(f, LMFDB) fraction of non-simple classes: hyp_count-weighted %.4f; among classes with hyp_count>0 %.4f; among all classes %.4f' % (
                S['red_lmfdb_hyp_weighted'], S['red_lmfdb_classes_hpos'], float(np.mean([not r['simple'] for r in lmf]))))
        M(); M('| reference | statistic | observed | expected | obs/exp | sigma(obs/exp) | z |'); M('|---|---|---|---|---|---|---|')
        S['expect'] = []
        stats = [('H-H pairs', S['O_hh'], Nh * (Nh - 1) / 2), ('T-T pairs', S['O_tt'], Nt * (Nt - 1) / 2), ('S-S pairs', S['O_ss'], Ns * (Ns - 1) / 2),
                 ('H-T pairs', S['O_ht'], Nh * Nt), ('H-S pairs', S['O_hs'], Nh * Ns), ('T-S pairs', S['O_ts'], Nt * Ns),
                 ('control ctrl-ctrl pairs', S['O_cc'], Nh * (Nh - 1) / 2), ('control H-ctrl pairs', S['O_hc'], Nh * Nh)]
        for rn, r in refs:
            for nm, O, mult in stats:
                o, e, ratio, sig, z = row(O, mult * r)
                M('| %s | %s | %d | %.1f | %.3f | %.3f | %+.2f |' % (rn, nm, o, e, ratio, sig, z))
                S['expect'].append(dict(ref=rn, stat=nm, obs=o, exp=e, ratio=ratio, sigma=sig, z=z))
            o, e, ratio, sig, z = row(S['O_mm'], Nh * (Nh - 1) / 2 * r)
            M('| %s | M-M pairs (plain model-sampled H) | %d | %.1f | %.3f | %.3f | %+.2f |' % (rn, o, e, ratio, sig, z))
        if lmf:
            o, e, ratio, sig, z = row(S['O_hh'], Nh * (Nh - 1) / 2 * r_wor); M('| LMFDB r without replacement | H-H pairs | %d | %.1f | %.3f | %.3f | %+.2f |' % (o, e, ratio, sig, z))
            p = h / H
            from scipy.special import gammaln
            with np.errstate(divide='ignore', invalid='ignore'):
                lC = lambda a, b: gammaln(a + 1) - gammaln(b + 1) - gammaln(a - b + 1)
                pwor = float((p * (1 - np.exp(lC(H - h, Nh) - lC(H, Nh)))).sum())
            pwr = float((p * (1 - (1 - p) ** Nh)).sum()); E_dist = float((1 - (1 - p) ** Nh).sum())
            M(); M('(e) expected fraction (uniform spread): %.4f with replacement, %.4f without replacement (hypergeometric finite-population correction)' % (pwr, pwor))
            M('(a) expected number of distinct classes among %d uniform hyperelliptic samples: %.1f' % (Nh, E_dist))
            S['e_expected'] = dict(with_repl=pwr, without_repl=pwor, E_dist_h=E_dist)
            sim = simulate(p, {'H': Nh, 'T': Nt, 'S': Ns}, 200, rng)
            M(); M('| statistic | observed | null mean | null sd | null 2.5% / 97.5% | P(null <= observed) |'); M('|---|---|---|---|---|---|')
            S['null'] = {}
            obsmap = {'H-H': S['O_hh'], 'T-T': S['O_tt'], 'S-S': S['O_ss'], 'H-T': S['O_ht'], 'H-S': S['O_hs'], 'T-S': S['O_ts'],
                      'dist_H': S['dist_h'], 'dist_T': S['dist_t'], 'dist_S': S['dist_s'], 'partner_T': S['partner_t'], 'partner_S': S['partner_s']}
            for key, ob in obsmap.items():
                a = np.array(sim[key], dtype=float); lo_, hi_ = np.percentile(a, [2.5, 97.5]); qt = float((a <= ob).mean())
                M('| %s | %s | %.2f | %.2f | %.2f / %.2f | %.3f |' % (key, ('%.4f' % ob) if isinstance(ob, float) else '%d' % ob, a.mean(), a.std(), lo_, hi_, qt))
                S['null'][key] = dict(obs=float(ob), mean=float(a.mean()), sd=float(a.std()), lo=float(lo_), hi=float(hi_), q=qt)
        for nm, arr in (('T', TPt), ('S', SPt)):
            st, dof, pv = two_sample_chi2([e[0] for e in arr], [e[0] for e in HPt])
            S['chi2_' + nm] = [st, dof, pv]
            M('two-sample chi-square on the trace e1 (%s vs H): chi2 = %.1f (dof %d), p = %.3g' % (nm, st, dof, pv))
        M('trace e1 mean/sd: H %.3f/%.3f, T %.3f/%.3f, S %.3f/%.3f' % (
            np.mean([e[0] for e in HPt]), np.std([e[0] for e in HPt]), np.mean([e[0] for e in TPt]), np.std([e[0] for e in TPt]),
            np.mean([e[0] for e in SPt]), np.std([e[0] for e in SPt])))
        R[tag] = S
    out[q] = R
json.dump(out, open('analysis.json', 'w'), indent=1, default=float)
open('analysis_tables.md', 'w').write('\n'.join(md) + '\n')
