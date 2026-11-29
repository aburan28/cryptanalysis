#!/usr/bin/env python3
"""Run one dim-41 arm under a hard wall cap (timeout(1) on a child process).

usage: run_arm.py INSTANCE(rsa155|syn) ARM(lll_compress|lll_reduce_hp) [CAP_SECS]
Local development check, not a benchmark record, [pcc:unverified].
Appends one JSON row to results.jsonl (single O_APPEND write) and the raw child
stdout to work/<instance>_<arm>.stdout.
"""
import json, os, subprocess, sys, time, signal, datetime
HERE = os.path.dirname(os.path.abspath(__file__))
inst, arm = sys.argv[1], sys.argv[2]
cap = int(sys.argv[3]) if len(sys.argv) > 3 else 7200
man = json.load(open(f"{HERE}/seeds.json"))
cell = next(c for c in man["cells"] if c["instance"] == inst)
REP = os.environ.get("REP", "")
tag = f"{inst}_{arm}" + (f"_{REP}" if REP else "")
prefix = f"{HERE}/work/{tag}"
cmd = ["timeout", "-s", "TERM", "-k", "60", str(cap), f"{HERE}/coprsa_dim41.bin", "run", "--instance", inst,
       "--m", str(cell["m"]), "--u", str(cell["unknown_bits_u"]), "--arm", arm, "--prefix", prefix]
if arm == "fplll_lll_reference":
    cmd = ["timeout", "-s", "TERM", "-k", "60", str(cap), sys.executable, f"{HERE}/fplll_ref.py", inst]
elif inst == "syn":
    cmd += ["--inst-seed", cell["instance_seed_hex"], "--bits", "512"]
now = lambda: datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
la = lambda: open("/proc/loadavg").read().strip()
hb = open(f"{HERE}/work/{tag}.heartbeat", "a")
start_iso, start_la, t0 = now(), la(), time.monotonic()
print(f"[{start_iso}] start {tag} cap={cap}s loadavg={start_la}", file=hb, flush=True)
out = open(f"{prefix}.stdout", "w")
p = subprocess.Popen(cmd, stdout=out, stderr=subprocess.PIPE, text=True)
last = t0
while True:
    pid, status, ru = os.wait4(p.pid, os.WNOHANG)
    if pid:
        break
    time.sleep(2)
    if time.monotonic() - last >= 300:
        last = time.monotonic()
        extra = ""
        try:
            kid = subprocess.run(["pgrep", "-P", str(p.pid)], capture_output=True, text=True).stdout.split()[0]
            st = open(f"/proc/{kid}/stat").read().rsplit(")", 1)[1].split()
            hwm = [l for l in open(f"/proc/{kid}/status") if l.startswith("VmHWM")][0].split()[1]
            extra = f" child_cpu={(int(st[11]) + int(st[12])) / os.sysconf('SC_CLK_TCK'):.0f}s VmHWM={hwm}kB"
        except Exception:
            pass
        print(f"[{now()}] running wall={last - t0:.0f}s loadavg={la()}{extra}", file=hb, flush=True)
wall = time.monotonic() - t0
end_iso, end_la = now(), la()
out.close()
err = p.stderr.read()
code = os.waitstatus_to_exitcode(status)
stages = {}
for line in open(f"{prefix}.stdout"):
    try:
        j = json.loads(line); stages[j["stage"]] = j
    except Exception:
        pass
timed_out = (code == 124) or (code in (-9, 137) and wall >= cap - 5)  # timeout -s TERM exits 124; -k 60 escalates to KILL
row = dict(rep=REP or "r1", arm=arm, instance=inst, cell_id=cell["cell_id"], m=cell["m"], t=cell["t"], dim=cell["dim"], u=cell["unknown_bits_u"],
           k_known=cell["known_bits_k"], theory_finite_bits=cell["theory_finite_bits"],
           status="timeout" if timed_out else ("ok" if code == 0 else f"child_failed_exit_{code}"),
           exit_code=code, cap_secs=cap, wall_s=wall, cpu_user_s=ru.ru_utime, cpu_sys_s=ru.ru_stime,
           cpu_total_s=ru.ru_utime + ru.ru_stime, max_rss_kb=ru.ru_maxrss,
           start_utc=start_iso, end_utc=end_iso, loadavg_start=start_la, loadavg_end=end_la,
           stages=stages, stderr_tail=err[-400:],
           reduce_wall_s=stages.get("reduced", {}).get("reduce_wall_s"),
           reduce_cpu_s=stages.get("reduced", {}).get("reduce_cpu_s"),
           reduce_status=stages.get("reduced", {}).get("status"),
           lll_reduced_exact=stages.get("certified", {}).get("lll_reduced_exact"),
           volume_preserved=stages.get("certified", {}).get("volume_preserved"),
           lll_reduced_exact_fplll_is_reduced=stages.get("certified", {}).get("lll_reduced_exact_fplll_is_reduced"),
           first_vector_vanishes_at_true_x0=stages.get("recovered", {}).get("first_vector_vanishes_at_true_x0"),
           p_recovered_pq_eq_n=stages.get("recovered", {}).get("success"),
           matches_true_p=stages.get("recovered", {}).get("matches_true_p"),
           label="local development check, not a benchmark record, [pcc:unverified]")
fd = os.open(f"{HERE}/results.jsonl", os.O_WRONLY | os.O_APPEND | os.O_CREAT)
os.write(fd, (json.dumps(row) + "\n").encode()); os.close(fd)
print(f"[{end_iso}] end {tag} status={row['status']} wall={wall:.1f}s cpu={row['cpu_total_s']:.1f}s rss={ru.ru_maxrss}kB loadavg={end_la}", file=hb, flush=True)
print(json.dumps({k: row[k] for k in ("arm","instance","status","wall_s","cpu_total_s","max_rss_kb","lll_reduced_exact","p_recovered_pq_eq_n")}))
