import sys, json
from cert2p import *
for p in sys.argv[1:]:
    o, rows = run_file2(p)
    print(p, dict(o), flush=True)
