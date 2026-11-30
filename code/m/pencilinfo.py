"""Agent M: pencil invariants (generic rank, dim span{N_w}, common kernels, compression via
k/pencil.analyse) of a stored family at given orientations.  usage: pencilinfo.py file.jsonl idx x1,x2"""
import sys, os, json, random
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..", "k")); sys.path.insert(0, os.path.join(HERE, "..", "referee4"))
import tlib
from tlib import fz
from r4lib import rank, rnd
import pencil as kp
d = [json.loads(l) for l in open(sys.argv[1])][int(sys.argv[2])]
items = [(fz(A), fz(B)) for A, B in d["family"]]
NX = len(items[0][0]) + len(items[0][1]) - 1
pmap = {}
for A, B in items:
    u, w = sorted(A & B); pmap[u] = w; pmap[w] = u
for u in range(NX): pmap.setdefault(u, u ^ 1)
rng = random.Random(3)
for x in map(int, sys.argv[3].split(",")):
    Pi, K, Ns = tlib.pencil(items, x, pmap, tlib.rand_beta(pmap, rng))
    t = len(Pi)
    res = kp.analyse([Ns[w] for w in K], t)
    res["dim_span"] = rank([[v for row in Ns[w] for v in row] for w in K])
    print(x, json.dumps({k: res[k] for k in ("n", "generic_rank", "dim_span", "common_right_kernel", "common_left_kernel", "dim_UR", "dim_UL", "compression", "is_compression", "V_coordinate", "W_coordinate")}))
