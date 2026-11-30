import sys
from pmlib import items
from cuts import thmU_cuts
from lpbound import lp
a, b = int(sys.argv[1]), int(sys.argv[2])
it = items(a, b)
U = thmU_cuts(a, b, it, maxz=int(sys.argv[3]) if len(sys.argv) > 3 else 1)
print(len(U))
v, x = lp(a, b, 2, extra_rows=[(c, bd) for c, bd, _ in U])
print("LP+U", v)
