set -e
k=$1; j=$2; i=$3; name=$k-$j-$i
root=/tmp/T783
/tmp/T781-env/bin/python -B joint.py $root $k $j $i >$root/status$name
python3 -B pin.py $root $i $((k+j)) $root/joint$name >$root/pre$name
$root/fill $i 4000000 $root/final$name $((k+j-1)) $k <$root/pre$name >$root/log$name
tail -1 $root/log$name
