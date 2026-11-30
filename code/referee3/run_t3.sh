#!/bin/sh
# PM / Theorem C checks, 4 shards per set (at most 4 processes at once)
cd "$(dirname "$0")"
for S in pm adv_pm_only sat fcores; do
  for k in 0 1 2 3; do
    py -3.14 t3_pm_C.py $S 0 40 $((21+k)) $k 4 > logs/t3_${S}_$k.json 2>logs/t3_${S}_$k.err &
  done
  wait
done
for k in 0 1 2 3; do
  py -3.14 t3_pm_C.py np1 300 40 $((31+k)) $k 4 > logs/t3_np1_$k.json 2>logs/t3_np1_$k.err &
done
wait
py -3.14 t3_pm_C.py cex 0 4 41 > logs/t3_cex_0.json 2>logs/t3_cex_0.err
py -3.14 t3_pm_C.py pmnodisj 0 1 42 > logs/t3_pmnodisj_0.json 2>logs/t3_pmnodisj_0.err
echo done > logs/t3_done
