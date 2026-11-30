#!/bin/sh
# agent H checks, P6 rerun, two more saturated-PM searches (4 processes)
cd "$(dirname "$0")"
py -3.14 t7_h.py 9 0.4 > logs/t7_h.json 2>logs/t7_h.err &
py -3.14 t4_p6.py 6 300 > logs/t4_p6b.json 2>logs/t4_p6b.err &
py -3.14 t6_satsearch.py 5 6 150 6 > logs/t6_5_6_s6.json 2>logs/t6_5_6_s6.err &
py -3.14 t6_satsearch.py 6 7 150 7 > logs/t6_6_7_s7.json 2>logs/t6_6_7_s7.err &
wait
echo done > logs/t7_done
