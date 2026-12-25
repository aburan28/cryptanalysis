#!/usr/bin/env python3.9
"""theory_t5: average-case (A1) analysis over isogeny classes, from avfq_smallq.tsv.

For each (g,q) cell with COMPLETE curve data (jacobian_count populated on all classes)
compute: class counts (empirical v_g), curve totals (empirical m_g), ppav totals on the
pp-populated subset (vs Howe's mean), the ratio-of-means of Jacobians to ppavs, the
per-class densities, and clustering diagnostics (variance, Herfindahl, max share,
Cauchy-Schwarz efficiency).

Usage: python3.9 analyze_means.py  (writes analyze_means.log)
"""
import math, sys, os
from collections import defaultdict

TSV = '/Volumes/SSD990/llm/tmp/opencode/hyperiso/avfq_smallq.tsv'
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'analyze_means.log')

def phi(n):
    r = n
    for p in {2,3,5,7,11,13}:
        if n % p == 0: r = r*(p-1)//p
    return r

def v_g(g):
    return (2**g / math.factorial(g)) * prod([ (2*j/(2*j-1))**(g+1-j) for j in range(1, g+1)])
def prod(xs):
    r = 1.0
    for x in xs: r *= x
    return r

def is_N(s): return s == '\\N'

CELLS = [(3,2),(3,3),(3,4),(3,5),(4,2),(4,3),(5,2),(2,3),(2,5)]  # last two: genus-2 control

rows = defaultdict(list)
with open(TSV) as f:
    hdr = f.readline().rstrip('\n').split('\t')
    ix = {c:i for i,c in enumerate(hdr)}
    for ln in f:
        p = ln.rstrip('\n').split('\t')
        g, q = int(p[ix['g']]), int(p[ix['q']])
        if (g,q) in CELLS:
            rows[(g,q)].append(p)

L = []
def w(s=''):
    L.append(s); print(s)

w('=== theory_t5 average-case (A1) analysis: %s ===' % os.path.basename(TSV))
w('c(g) = (g-2)(g-3)/2 ;  theoretical v_g, m_g=1 (g>=3), ppav const 2')
w()
for (g,q) in CELLS:
    rs = rows[(g,q)]
    n = len(rs)
    def gint(p, col):
        return None if is_N(p[ix[col]]) else int(p[ix[col]])
    jacs = [gint(p,'jacobian_count') for p in rs]
    hyps = [gint(p,'hyp_count') for p in rs]
    pps  = [gint(p,'principal_polarization_count') for p in rs]
    sizes= [gint(p,'size') for p in rs]
    npp = sum(1 for x in pps if x is not None)
    npp0 = sum(1 for x in pps if x == 0)
    njac = sum(1 for x in jacs if x is not None)
    c = g*(g-1)//2 + g*(g-1)//2  # placeholder
    cg = (g-2)*(g-3)//2
    d45 = g*(g+1)/4.0
    ddim = g*(g+1)/2.0
    rq = phi(q)/q
    w('--- g=%d q=%d : %d classes (jac populated on %d, pp populated on %d, of which pp=0: %d)'
      % (g,q,n,njac,npp,npp0))
    if njac != n:
        w('    curve data INCOMPLETE here -> excluded'); continue
    Sjac = sum(jacs); Shyp = sum(hyps)
    Snhyp = Sjac - Shyp
    mfac = 2 if g == 2 else 1          # twist constant m_g
    m_emp = Sjac / (mfac * q**(3*g-3))
    v_emp = n / (rq * q**d45)
    Hpred = 2*q**(2*g+1)/(q*q-1)       # odd-q standard hyperelliptic count
    w('    #curves (sum jac)      = %8d   m_g(q)= %6.3f  (theory %d) [twist const]' % (Sjac, m_emp, mfac))
    w('    #hyp curves (sum hyp)  = %8d   vs 2q^{2g+1}/(q^2-1) = %9.1f  (odd q only)' % (Shyp, Hpred))
    w('    #non-hyp curves        = %8d' % Snhyp)
    w('    #classes %6d ; v_g(q) = #cl/(r(q) q^{g(g+1)/4}) = %7.3f  vs v_%d = %7.3f'
      % (n, v_emp, g, v_g(g)))
    npos = sum(1 for x in jacs if x > 0)
    w('    classes with >=1 Jacobian: %d (%.1f%%)' % (npos, 100.0*npos/n))
    # pp-populated subset
    idxS = [i for i in range(n) if pps[i] is not None and pps[i] > 0]
    if not idxS:
        w('    no pp-populated classes'); continue
    Sp = sum(pps[i] for i in idxS)
    SjS = sum(jacs[i] for i in idxS); ShS = sum(hyps[i] for i in idxS)
    meanpp_howe = (2.0/(v_g(g)*rq)) * q**d45
    w('    pp-subset: %d classes (%.1f%% of all), sum pp = %d' % (len(idxS), 100.0*len(idxS)/n, Sp))
    w('      mean pp/class on subset = %7.3f ; Howe mean (all classes) = 2q/(v_g phi) q^{g(g+1)/4} = %7.3f'
      % (Sp/len(idxS), meanpp_howe))
    # representativeness of the subset (jac/hyp means inside vs outside)
    out = [i for i in range(n) if not (pps[i] is not None and pps[i] > 0)]
    if out:
        w('      mean jac inside/outside subset: %.3f / %.3f ; mean hyp: %.3f / %.3f'
          % (SjS/len(idxS), sum(jacs[i] for i in out)/len(out),
             ShS/len(idxS), sum(hyps[i] for i in out)/len(out)))
    # ratio of means vs per-class density (non-hyperelliptic)
    ds = [(jacs[i]-hyps[i])/pps[i] for i in idxS]
    dsa = [jacs[i]/pps[i] for i in idxS]
    R_nh = (SjS - ShS)/Sp
    R_all = SjS/Sp
    mean_d = sum(ds)/len(ds)
    mean_da = sum(dsa)/len(dsa)
    w('      RATIO OF MEANS (non-hyp) sum(jac-hyp)/sum pp = %.4f  / q^{-c(g)} (c=%d) = %.4f'
      % (R_nh, cg, R_nh / q**(-cg)))
    w('      RATIO OF MEANS (all jac)  sum jac/sum pp    = %.4f  / q^{-c(g)}        = %.4f'
      % (R_all, R_all / q**(-cg)))
    w('      per-class mean density (non-hyp, unweighted over classes) = %.4f ; (all jac) %.4f'
      % (mean_d, mean_da))
    # clustering diagnostics on the pp-subset
    var_d = sum((x-mean_d)**2 for x in ds)/len(ds)
    sum_j2_pp = sum((jacs[i]-hyps[i])**2/pps[i] for i in idxS)
    SnhS = SjS - ShS
    eff = (SnhS*SnhS)/(Sp*sum_j2_pp) if sum_j2_pp > 0 else float('nan')
    Hj = sum(jacs[i]**2 for i in idxS)/(SjS*SjS) if SjS else float('nan')
    Hp = sum(pps[i]**2 for i in idxS)/(Sp*Sp)
    maxshare_j = max(jacs[i] for i in idxS)/SjS if SjS else float('nan')
    maxshare_p = max(pps[i] for i in idxS)/Sp
    var_j = sum((jacs[i]-SjS/len(idxS))**2 for i in idxS)/len(idxS)
    nS = len(idxS)
    w('      CLUSTERING (pp-subset, %d classes):' % nS)
    w('        var of density d_c (non-hyp) = %.4f (mean^2 = %.4f)  -> CV^2 = %.3f'
      % (var_d, mean_d**2, var_d/mean_d**2 if mean_d else float('nan')))
    w('        Cauchy-Schwarz efficiency e = (sum nhjac)^2/((sum pp)(sum nhjac^2/pp)) = %.4f  (1 = perfect concentration)'
      % eff)
    w('          Poisson-expected e = S_nh/(S_nh + #classes) = %.4f  [S_nh = %d]'
      % (SnhS/(SnhS + nS) if SnhS else float('nan'), SnhS))
    w('        Herfindahl jac H_j = %.5f ; pp H_p = %.4f ; H_j/H_p = %.3f ; uniform pred 1/nS = %.5f'
      % (Hj, Hp, Hj/Hp if Hp else float('nan'), 1.0/nS))
    w('        max share of Jacobians in one class = %.4f (uniform pred %.5f; max pp share %.4f)'
      % (maxshare_j, 1.0/nS, maxshare_p))
    w('        var of jac_count over classes = %.2f (mean %.2f)' % (var_j, SjS/nS))
    # Poisson-proportional null: nhjac_c ~ Poisson(rho*pp_c) => sum nhjac^2 = S_nh^2*H_p + S_nh
    nh = [jacs[i]-hyps[i] for i in idxS]
    obs_sq_nh = sum(x*x for x in nh)
    SnhS2 = sum(nh)
    pred_sq_nh = SnhS2*SnhS2*Hp + SnhS2
    psi_nh = obs_sq_nh/pred_sq_nh if pred_sq_nh else float('nan')
    obs_sq_a = sum(x*x for x in [jacs[i] for i in idxS])
    pred_sq_a = SjS*SjS*Hp + SjS
    psi_a = obs_sq_a/pred_sq_a if pred_sq_a else float('nan')
    w('        Poisson-proportional null (jac_c ~ Poisson(rho pp_c)): sum nhjac^2 obs = %d, pred = %.0f,'
      % (obs_sq_nh, pred_sq_nh))
    w('          overdispersion psi = obs/pred = %.3f (non-hyp); %.3f (all jac)  [1 = no clustering beyond shot noise]'
      % (psi_nh, psi_a))
    # correlation between Jacobians and class pp-size
    mp_ = Sp/nS; mj_ = SjS/nS
    cov = sum((jacs[i]-mj_)*(pps[i]-mp_) for i in idxS)/nS
    r_pj = cov/math.sqrt(sum((jacs[i]-mj_)**2 for i in idxS)/nS * sum((pps[i]-mp_)**2 for i in idxS)/nS)
    w('        Pearson r(jac_count, pp_count) on subset = %.3f' % r_pj)
    z = [i for i in idxS if jacs[i]-hyps[i] == 0]
    nz = [i for i in idxS if jacs[i]-hyps[i] > 0]
    if z and nz:
        w('        classes with 0 non-hyp Jacobians: %d/%d, their mean pp = %.2f vs mean pp of the rest = %.2f'
          % (len(z), nS, sum(pps[i] for i in z)/len(z), sum(pps[i] for i in nz)/len(nz)))
    # global (all-classes) ratio-of-means using Howe's asymptotic mean pp per class
    mean_jac_all = Sjac/n
    R_glob = mean_jac_all/meanpp_howe
    R_glob_nh = (mean_jac_all - Shyp/n)/meanpp_howe
    w('        GLOBAL ratio-of-means via Howe mean pp: all jac %.4f (norm %.4f); non-hyp %.4f (norm %.4f)'
      % (R_glob, R_glob/q**(-cg), R_glob_nh, R_glob_nh/q**(-cg)))
    # clustering over ALL classes (jac known everywhere at these cells)
    HjAll = sum(x*x for x in jacs)/(Sjac*Sjac) if Sjac else float('nan')
    maxjAll = max(jacs)/Sjac if Sjac else float('nan')
    w('        [all %d classes] H_jac = %.5f (uniform pred %.6f) ; max share = %.4f ; sum jac^2 = %d'
      % (n, HjAll, 1.0/n, maxjAll, sum(x*x for x in jacs)))
    # second-moment vs C-S bound over all classes
    w('        [all classes] sum jac^2 = %d vs (sum jac)^2/#classes = %.0f  (C-S floor)'
      % (sum(x*x for x in jacs), Sjac*Sjac/n))
    w()

with open(OUT,'w') as f:
    f.write('\n'.join(L) + '\n')
