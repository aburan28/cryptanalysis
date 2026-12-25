#!/bin/bash
# (b) diff RESULTS.md against the round-2 reading; regenerate with old and new make_results.py on a COPY of the lane.
# local development check, not a benchmark record, [pcc:unverified]. Analysis only; writes only under $T and item6/.
set -u
LANE=/home/user/cryptanalysis/research/rsa_classical_leads_20261129/rsaorc
TOOLS=/home/user/cryptanalysis/tools/rsa_oracle
S=/tmp/claude-0/-home-user/133cecb8-4534-518e-a915-a323fa08121d/scratchpad
T=$S/item6_lane; rm -rf $T; mkdir -p $T/repair
cp $LANE/results.json $LANE/seeds.json $T/; cp $LANE/repair/results.json $LANE/repair/seeds.json $LANE/repair/REPAIR_SECTION.md $T/repair/
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=$TOOLS
echo "loadavg start: $(cat /proc/loadavg)"
python3 $S/make_results.old --lane $T --skip-verify --out $T/RESULTS.regen_old.md; echo "old generator exit $?"
cmp $T/RESULTS.regen_old.md $S/RESULTS.old && echo "old generator output == RESULTS.old (byte-identical)"
python3 $TOOLS/make_results.py --lane $T --skip-verify --out $T/RESULTS.regen_new.md; echo "new generator exit $?"
echo "--- new generator output vs committed/working RESULTS.md:"
diff $T/RESULTS.regen_new.md $LANE/RESULTS.md; echo "diff exit $? (1 = differs)"
echo "--- RESULTS.old vs RESULTS.md:"
diff $S/RESULTS.old $LANE/RESULTS.md | cut -c1-200; 
echo "changed-line count (lines starting < or >):" $(diff $S/RESULTS.old $LANE/RESULTS.md | grep -c '^[<>]')
echo "--- git: is RESULTS.md modified vs HEAD?"; (cd /home/user/cryptanalysis && git diff --stat HEAD -- research/rsa_classical_leads_20261129/rsaorc/RESULTS.md tools/rsa_oracle/make_results.py; git status --short research/rsa_classical_leads_20261129/rsaorc tools/rsa_oracle)
echo "--- summary.json regenerated vs stored:"; cmp $T/repair/summary.json $LANE/repair/summary.json && echo identical
sha256sum $S/RESULTS.old $LANE/RESULTS.md $T/RESULTS.regen_old.md $T/RESULTS.regen_new.md
echo "loadavg end: $(cat /proc/loadavg)"
