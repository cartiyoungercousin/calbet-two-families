#!/bin/sh
# run Theorem Q# checks on all sets, 4 shards each (at most 4 processes at once)
cd "$(dirname "$0")"
for S in np1 fcores adv_odd adv_even adv_even2; do
  for k in 0 1 2 3; do
    py -3.14 t2_qsharp.py $S 0 60 $((11+k)) $k 4 > logs/t2_${S}_$k.json 2>logs/t2_${S}_$k.err &
  done
  wait
done
echo done > logs/t2_done
