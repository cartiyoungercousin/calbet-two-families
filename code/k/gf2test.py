import sys, json
from gf2m0 import *
fn, lim = sys.argv[1], int(sys.argv[2])
st = dict(n=0, all_x=0, some_x=0, orient=0, ok=0, single=0)
fails = []
for ln, line in enumerate(open(fn)):
    if ln >= lim: break
    d = json.loads(line); fam = Fam(d["family"])
    g = []
    for x in fam.X:
        Z = good_Z(fam, x)
        g.append(Z is not None)
        st["single"] += Z is not None and len(Z) == 1
    st["n"] += 1; st["all_x"] += all(g); st["some_x"] += any(g); st["orient"] += len(g); st["ok"] += sum(g)
    if not any(g): fails.append(d.get("name"))
print(fn, json.dumps(st), fails[:10])
