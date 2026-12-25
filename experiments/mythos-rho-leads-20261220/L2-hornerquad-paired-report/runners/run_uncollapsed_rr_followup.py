#!/usr/bin/env python3
"""Targeted uncensored follow-up for Track B (2026-12-05):
1. Direct empirical proof of Etale (qdim = 1) vs Fat-Pullback (qdim = m!) multiplicity
   comparing B3_Sym_RR_GraeffeChain vs B4_Sym_RR_HornerQuad at m = 3, 4 (t = 2, 3) and
   m = 5 (t = 3 with -t 4).
2. Uncensored D(5, 4) and D(6, 4) measurement comparing 20-var quadratic B4_Sym_RR_HornerQuad
   against 15-var cubic-quotient B4q_Sym_RR_QuotDiv (X^8 = Q_3*U_theta + R_3, R_3^2 = Q_4*U_theta + c).

Strictly ordinary curves only (j != 0, 1728), pure algebraic elimination only (zero BSGS/rho).
"""

from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path
from typing import Optional

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_uncollapsed_rr_norm_msolve import (
    DATA_DIR,
    OrdinaryPrimeCurve,
    Poly,
    build_arm_b3_sym_rr_graeffe_chain,
    build_arm_b4_sym_rr_horner_quad,
    build_rr_norm_polynomials,
    interpolate_rr_theta_witness,
    p_add,
    p_const,
    p_deg,
    p_mul,
    p_scale,
    p_sub,
    p_var,
    poly_from_roots_fp,
    poly_mod_monic_fp,
    run_msolve_cell,
    select_kummer_coset_and_targets,
)


def poly_divmod_monic_fp(dividend: list[int], monic_u: list[int], p: int) -> tuple[list[int], list[int]]:
    """Return (quotient, remainder) of dividend(X) / monic_u(X) over F_p."""
    m = len(monic_u) - 1
    assert monic_u[m] == 1
    rem = [x % p for x in dividend]
    if len(rem) < m + 1:
        while len(rem) < m:
            rem.append(0)
        return [0], rem[:m]
    q = [0] * (len(rem) - m)
    for deg in range(len(rem) - 1, m - 1, -1):
        lead = rem[deg] % p
        q[deg - m] = lead
        if lead != 0:
            shift = deg - m
            for k in range(m):
                rem[shift + k] = (rem[shift + k] - lead * monic_u[k]) % p
        rem[deg] = 0
    return q, [x % p for x in rem[:m]]


def build_arm_b4q_sym_rr_quotdiv(
    curve: OrdinaryPrimeCurve,
    m: int,
    t: int,
    alpha: int,
    target: tuple[int, int],
    planted_pts: Optional[list[tuple[int, int]]],
) -> tuple[list[str], list[Poly], Optional[list[int]]]:
    """Compact polynomial Euclidean division chain without vk alias variables:
    - Step j0 (2^{j0} >= m): X^{2^{j0}} = Q_{j0}(X) * U_theta(X) + R_{j0}(X)
      where Q_{j0} is monic of degree d0 = 2^{j0} - m, with top coeff 1 and free q_{j0, 0..d0-1}!
      Notice deg(Q_{j0} * U_theta) = 1 + 2 = 3, eliminating ALL 5 vk alias variables!
    - Subsequent steps j -> j + 1: R_j(X)^2 = Q_{j+1}(X) * U_theta(X) + R_{j+1}(X)
      with Q_{j+1} of degree m - 2 (m - 1 vars), deg(Q_{j+1} * U_theta) = 3!
    At (m=5, t=4): 4 (theta) + 3 (q3_0..2) + 5 (r3_0..4) + 4 (q4_0..3) = 16 vars (or 15 vars since q3_2 = -U_4(theta)!)
    """
    p = curve.p
    c_coset = pow(alpha, 1 << t, p)
    names: list[str] = []
    _, u_polys = build_rr_norm_polynomials(curve, m, target, names)
    u_full = list(u_polys) + [p_const(1, p)]  # degree m, monic

    eqs: list[Poly] = []
    wit_aux: list[int] = []
    xs_val = [pt[0] for pt in planted_pts] if planted_pts is not None else None
    u_num = poly_from_roots_fp(xs_val, p) if xs_val is not None else None

    j0 = 1
    while (1 << j0) < m:
        j0 += 1
    init_deg = 1 << j0
    d0 = init_deg - m  # e.g. 8 - 5 = 3 for m=5, j0=3

    # Q_{j0}(X) = X^{d0} - U_{m-1}(theta)*X^{d0-1} + sum_{k=0}^{d0-2} q0_k X^k
    q0_polys: list[Poly] = []
    q0_num: Optional[list[int]] = None
    r_num: Optional[list[int]] = None
    if u_num is not None:
        div0 = [0] * init_deg + [1]
        q0_num, r_num = poly_divmod_monic_fp(div0, u_num, p)
        assert len(q0_num) == d0 + 1 and q0_num[d0] == 1

    for k in range(d0 + 1):
        if k == d0:
            q0_polys.append(p_const(1, p))
        elif k == d0 - 1:
            # Exact top quotient identity: q0_{d0-1} == -U_{m-1}(theta) (eliminates 1 variable!)
            q0_polys.append(p_scale(u_polys[m - 1], p - 1, p))
        else:
            qi = len(names)
            names.append(f"q{j0}_{k}")
            q0_polys.append(p_var(qi, p))
            if q0_num is not None:
                wit_aux.append(q0_num[k] % p)

    # Product Q_{j0}(X) * U_theta(X) has degree init_deg, with coeff[init_deg] == 1 and coeff[init_deg-1] == 0!
    prod0 = [p_const(0, p) for _ in range(init_deg + 1)]
    for a_i, qp in enumerate(q0_polys):
        for b_i, up in enumerate(u_full):
            prod0[a_i + b_i] = p_add(prod0[a_i + b_i], p_mul(qp, up, p), p)
    assert not prod0[init_deg - 1]  # identically zero!

    # Degrees m .. init_deg - 2 must vanish: prod0[deg] == 0
    for deg in range(m, init_deg - 1):
        eqs.append(prod0[deg])

    # Remainder at j0 is R_{j0}[k] = -prod0[k] for k = 0..m-1
    rem_polys = [p_scale(prod0[k], p - 1, p) for k in range(m)]

    for j in range(j0, t):
        # Materialize R_j(X) = sum_{k=0}^{m-1} r_{j,k} X^k
        r_vars: list[Poly] = []
        for k in range(m):
            ri = len(names)
            names.append(f"r{j}_{k}")
            eqs.append(p_sub(p_var(ri, p), rem_polys[k], p))
            r_vars.append(p_var(ri, p))
            if r_num is not None:
                wit_aux.append(r_num[k] % p)

        # Next step: R_j(X)^2 = Q_{j+1}(X) * U_theta(X) + R_{j+1}(X), deg(Q_{j+1}) = m - 2
        q_next: list[Poly] = []
        qn_num: Optional[list[int]] = None
        rn_num: Optional[list[int]] = None
        if r_num is not None and u_num is not None:
            sq_num = [0] * (2 * m - 1)
            for a_i in range(m):
                for b_i in range(m):
                    sq_num[a_i + b_i] = (sq_num[a_i + b_i] + r_num[a_i] * r_num[b_i]) % p
            qn_num, rn_num = poly_divmod_monic_fp(sq_num, u_num, p)
            while len(qn_num) < m - 1:
                qn_num.append(0)
        for k in range(m - 1):
            qi = len(names)
            names.append(f"q{j + 1}_{k}")
            q_next.append(p_var(qi, p))
            if qn_num is not None:
                wit_aux.append(qn_num[k] % p)

        # diff(X) = R_j(X)^2 - Q_{j+1}(X) * U_theta(X) of degree <= 2m - 2:
        # For deg = m .. 2m - 2, diff[deg] == 0 (noting q_{j+1, deg-m} appears linearly on X^m of U_theta!)
        diff = [p_const(0, p) for _ in range(2 * m - 1)]
        for a_i in range(m):
            for b_i in range(m):
                diff[a_i + b_i] = p_add(diff[a_i + b_i], p_mul(r_vars[a_i], r_vars[b_i], p), p)
        for a_i, qp in enumerate(q_next):
            for b_i, up in enumerate(u_full):
                diff[a_i + b_i] = p_sub(diff[a_i + b_i], p_mul(qp, up, p), p)

        for deg in range(m, 2 * m - 1):
            eqs.append(diff[deg])
        rem_polys = diff[:m]
        r_num = rn_num

    # Final remainder R_t(X) == c_coset
    if r_num is not None:
        assert r_num[0] % p == c_coset and all(v % p == 0 for v in r_num[1:])
    eqs.append(p_sub(rem_polys[0], p_const(c_coset, p), p))
    for k in range(1, m):
        eqs.append(rem_polys[k])

    wit = None
    if planted_pts is not None:
        theta_vals = interpolate_rr_theta_witness(curve, m, planted_pts, target)
        wit = theta_vals + wit_aux
    return names, eqs, wit


def run_msolve_mt(
    cell_id: str,
    names: list[str],
    eqs: list[Poly],
    p: int,
    witness: Optional[list[int]],
    threads: int = 4,
    timeout_s: float = 180.0,
    gb_only: bool = False,
) -> dict:
    # Temporarily run msolve with `-t threads` via subprocess
    import subprocess
    import time
    from run_uncollapsed_rr_norm_msolve import LOGS_DIR, MSOLVE_BIN, p_eval, p_to_msolve, parse_msolve_verbose

    if witness is not None:
        assert len(witness) == len(names), f"{cell_id}: len(witness)={len(witness)} != {len(names)}"
        for i, eq in enumerate(eqs):
            assert p_eval(eq, witness, p) == 0, f"{cell_id}: eq {i} != 0 on witness"

    LOGS_DIR.mkdir(parents=True, exist_ok=True)
    in_path = LOGS_DIR / f"{cell_id}.ms"
    out_path = LOGS_DIR / f"{cell_id}.out"
    err_path = LOGS_DIR / f"{cell_id}.err"
    poly_lines = [p_to_msolve(eq, names, p) for eq in eqs if eq]
    in_path.write_text(",".join(names) + "\n" + str(p) + "\n" + ",\n".join(poly_lines) + "\n", encoding="utf-8")

    cmd = [str(MSOLVE_BIN), "-t", str(threads), "-v", "2"]
    if gb_only:
        cmd.extend(["-g", "1"])
    cmd.extend(["-f", str(in_path), "-o", str(out_path)])
    t0 = time.perf_counter()
    timed_out = False
    try:
        proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=timeout_s, check=False, text=True)
        wall_s = time.perf_counter() - t0
        stderr_text = proc.stderr + "\n" + proc.stdout
        rc = proc.returncode
    except subprocess.TimeoutExpired as exc:
        wall_s = time.perf_counter() - t0
        timed_out = True
        stderr_text = ((exc.stderr or b"").decode("utf-8", errors="replace") if isinstance(exc.stderr, bytes) else (exc.stderr or ""))
        rc = -9

    err_path.write_text(stderr_text, encoding="utf-8")
    out_text = out_path.read_text(encoding="utf-8") if out_path.is_file() else ""
    parsed = parse_msolve_verbose(stderr_text, out_text)
    if in_path.is_file() and in_path.stat().st_size > 200_000:
        in_path.unlink()
    if out_path.is_file() and out_path.stat().st_size > 200_000:
        out_path.unlink()
    return {
        "cell_id": cell_id,
        "p": p,
        "nvars": len(names),
        "neqs": len(poly_lines),
        "max_input_deg": max((p_deg(eq) for eq in eqs), default=0),
        "timed_out": timed_out,
        "returncode": rc,
        "wall_s": round(wall_s, 4),
        **parsed,
    }


def select_coset_relaxed(curve: OrdinaryPrimeCurve, m: int, t: int):
    import itertools
    from run_uncollapsed_rr_norm_msolve import primitive_two_power_root
    p = curve.p
    zeta = primitive_two_power_root(p, t)
    for alpha in range(1, p):
        xs = sorted({(alpha * pow(zeta, k, p)) % p for k in range(1 << t)})
        pts_avail = [pt for pt in (curve.lift_x(x) for x in xs) if pt is not None and pt[1] != 0]
        if len(pts_avail) < m:
            continue
        xs_set = set(xs)
        for comb in itertools.combinations(pts_avail, m):
            pts = list(comb)
            acc = pts[0]
            ok = True
            for nxt in pts[1:]:
                if acc is None or acc[0] == nxt[0]:
                    ok = False
                    break
                acc = curve.add(acc, nxt)
            if not ok or acc is None or acc[0] in xs_set or acc[1] == 0:
                continue
            for scalar in range(137, 337):
                r_gen = curve.mul(scalar, curve.g)
                if r_gen is not None and r_gen[0] not in xs_set and r_gen[0] != acc[0] and r_gen[1] != 0:
                    return alpha, pts, acc, r_gen
    raise RuntimeError(f"no suitable coset for m={m}, t={t}")


def main() -> None:
    c65537 = OrdinaryPrimeCurve("Fp65537_ord", 65537, 1, 154, 65167)
    records = []

    # Part 1: Direct empirical verification of qdim = m! on B3_Sym_RR_GraeffeChain vs qdim = 1 on B4_Sym_RR_HornerQuad!
    for m, t in ((3, 2), (3, 3), (4, 2), (4, 3)):
        alpha, pts, r_sat, r_gen = select_coset_relaxed(c65537, m, t)
        for arm_name, builder in (
            ("B3_Sym_RR_GraeffeChain", build_arm_b3_sym_rr_graeffe_chain),
            ("B4_Sym_RR_HornerQuad", build_arm_b4_sym_rr_horner_quad),
        ):
            for kind, t_pt, pl in (("planted", r_sat, pts), ("generic", r_gen, None)):
                names, eqs, wit = builder(c65537, m, t, alpha, t_pt, pl)
                cid = f"qdim_p65537_m{m}_t{t}_{arm_name}_{kind}"
                rec = run_msolve_mt(cid, names, eqs, c65537.p, wit, threads=4, timeout_s=60.0, gb_only=False)
                rec.update({"m": m, "t": t, "arm": arm_name, "kind": kind})
                records.append(rec)
                print(
                    f"[{cid}] nvars={rec['nvars']} deg_in={rec['max_input_deg']} -> "
                    f"status={rec['verdict']} D={rec['max_step_degree']} mat={rec['widest_matrix']} "
                    f"qdim={rec['qdim']} (m!={math.factorial(m)}) wall={rec['wall_s']}s",
                    flush=True,
                )

    # Part 2: Compact 15-var B4q_Sym_RR_QuotDiv at m = 5, 6 and t = 3, 4 (uncensored D(m, 3) -> D(m, 4)!)
    for m in (5, 6):
        for t in (3, 4):
            alpha, pts, r_sat, r_gen = select_kummer_coset_and_targets(c65537, m, t)
            for kind, t_pt, pl in (("planted", r_sat, pts), ("generic", r_gen, None)):
                names, eqs, wit = build_arm_b4q_sym_rr_quotdiv(c65537, m, t, alpha, t_pt, pl)
                cid = f"quotdiv_p65537_m{m}_t{t}_B4q_Sym_RR_QuotDiv_{kind}"
                rec = run_msolve_mt(cid, names, eqs, c65537.p, wit, threads=4, timeout_s=150.0, gb_only=False)
                rec.update({"m": m, "t": t, "arm": "B4q_Sym_RR_QuotDiv", "kind": kind})
                records.append(rec)
                print(
                    f"[{cid}] nvars={rec['nvars']} deg_in={rec['max_input_deg']} -> "
                    f"status={rec['verdict']}{'(TIMEOUT)' if rec['timed_out'] else ''} "
                    f"D={rec['max_step_degree']} mat={rec['widest_matrix']} "
                    f"qdim={rec['qdim']} wall={rec['wall_s']}s",
                    flush=True,
                )

    out_json = DATA_DIR / "uncollapsed_rr_norm_followup_20261205.json"
    raw = json.dumps({"schema": "prime-ic.uncollapsed-rr-norm-followup/v1", "records": records}, indent=2, sort_keys=True).encode("utf-8")
    out_json.write_bytes(raw)
    sha = hashlib.sha256(raw).hexdigest()
    print(f"[DONE FOLLOWUP] {len(records)} records -> {out_json} (sha256={sha})", flush=True)


if __name__ == "__main__":
    main()
