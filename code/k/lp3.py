import sys
from pmlib import items
from lpbound import lp
a, b = 5, 6
it = items(a, b)
Tcls = [[i for i in range(len(it)) if it[i][2] == t] for t in range(5)]
for k in [10, 15, 16, 20, 25, 30, 35]:
    # all T classes <= k
    rows = [(Tcls[t], k) for t in range(5)]
    v, x = lp(a, b, 2, extra_rows=rows)
    print("allT<=", k, round(v, 2), flush=True)
