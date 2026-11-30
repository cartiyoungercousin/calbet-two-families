#!/bin/sh
# P6, exhaustive and saturated-PM search (at most 4 processes at once)
cd "$(dirname "$0")"
py -3.14 t4_p6.py 5 300 > logs/t4_p6.json 2>logs/t4_p6.err &
py -3.14 t5_exh.py all 3 5 150 1 > logs/t5_all_3_5.json 2>logs/t5_all_3_5.err &
py -3.14 t5_exh.py pm 3 6 150 1 > logs/t5_pm_3_6.json 2>logs/t5_pm_3_6.err &
py -3.14 t6_satsearch.py 4 5 150 1 > logs/t6_4_5_s1.json 2>logs/t6_4_5_s1.err &
wait
py -3.14 t5_exh.py all 4 4 150 1 > logs/t5_all_4_4.json 2>logs/t5_all_4_4.err &
py -3.14 t5_exh.py pm 4 5 150 1 > logs/t5_pm_4_5.json 2>logs/t5_pm_4_5.err &
py -3.14 t6_satsearch.py 3 6 150 2 > logs/t6_3_6_s2.json 2>logs/t6_3_6_s2.err &
py -3.14 t6_satsearch.py 5 6 150 3 > logs/t6_5_6_s3.json 2>logs/t6_5_6_s3.err &
wait
py -3.14 t5_exh.py all 3 4 60 1 > logs/t5_all_3_4.json 2>logs/t5_all_3_4.err &
py -3.14 t5_exh.py pm 3 4 60 1 > logs/t5_pm_3_4.json 2>logs/t5_pm_3_4.err &
py -3.14 t6_satsearch.py 4 7 150 4 > logs/t6_4_7_s4.json 2>logs/t6_4_7_s4.err &
py -3.14 t6_satsearch.py 3 8 150 5 > logs/t6_3_8_s5.json 2>logs/t6_3_8_s5.err &
wait
echo done > logs/t456_done
