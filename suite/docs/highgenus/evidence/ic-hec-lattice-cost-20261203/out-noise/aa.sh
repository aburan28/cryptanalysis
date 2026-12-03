S=/tmp/claude-0/-home-user/f2993da8-1953-5c5e-b5d3-606b36d209bb/scratchpad/i27
: > aa.tsv
for i in 1 2 3; do for arm in C D; do for c in "g16-f7:--genus 16 --p 7 --source random --seed 2" "g20-f5:--genus 20 --p 5 --source random --seed 1"; do
  name=${c%%:*}; args=${c#*:}
  $S/ca-ic-$arm hec run $args --json > $name-$arm-$i.json 2>/dev/null
  python3 -c "import json;r=json.load(open('$name-$arm-$i.json'));print('$name\t$arm\t$i\t%.2f\t%.2f'%(r['seconds_total'],r['group']['order_phase']['seconds']))" >> aa.tsv
done; done; done
echo AA_DONE >> aa.tsv
