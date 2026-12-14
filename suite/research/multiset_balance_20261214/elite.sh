set -eu
k=17
j=$1
i=$2
r=/tmp/T785
base=/tmp/T783/extra
parent=../multiset_packing_20261214
name=$k-$j-$i
/tmp/T781-env/bin/python -B elite.py $base $k $j $i $r >$r/status$name
python3 -B $parent/pin.py $base $i $((k+j)) $r/joint$name >$r/start$name
$base/complete $i 2500000 $r/seed$name $((k+j-1)) $k <$r/start$name >$r/best$name
$r/relax $base/ten $r/seed$name $i $((k+j)) 6000000 $r/res$name >$r/score$name 2>$r/details$name
cat $r/score$name
