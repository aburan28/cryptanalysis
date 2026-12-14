set -eu
r=/tmp/T790
base=/tmp/T783/extra
p=../multiset_packing_20261214
i=$1; j=$2
n=18-$j-$i
/tmp/T781-env/bin/python -B seeds.py $base 18 $j $i $r >$r/status$n
python3 -B $p/pin.py $base $i $((18+j)) $r/joint$n >$r/start$n
$base/complete $i 1800000 $r/cols$n $((17+j)) 18 <$r/start$n >$r/best$n
python3 -B from_colors.py $base/masks $r/cols$n >$r/seed$n
$r/joint $base $r/seed$n $i 18 9500000 $r/res$n >$r/score$n 2>$r/details$n
