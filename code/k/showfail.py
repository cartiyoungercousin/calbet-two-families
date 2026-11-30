import sys, os, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "referee4"))
from r4lib import Fam
from itools import partner, pair
name, x, p = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
for line in open("../i/data/sat.jsonl"):
    d = json.loads(line)
    if d["name"] == name: break
fam = Fam(d["family"]); xp = partner(fam, x); P = pair(x, xp)
sub = Fam([fam.items[i] for i in range(fam.m) if fam.T[i] != P or i == p])
print("PM", sorted(map(sorted, sub.Tset)), "x", x, "x'", xp, "m", sub.m)
def st(i, u):
    if u in sub.T[i]: return "T"
    if u in sub.S[i]: return "S"
    if u in sub.C[i]: return "C"
    return "R"
cl = {}
for i in range(sub.m):
    c = "Pi" if sub.T[i] == P else ("al" if (x in sub.S[i] and xp in sub.C[i]) else ("be" if (x in sub.C[i] and xp in sub.S[i]) else "o"))
    cl[i] = c
    print(i, c, "T", sorted(sub.T[i]), "S", sorted(sub.S[i]), "C", sorted(sub.C[i]), "r", sorted(sub.R[i]))
hard = [i for i in cl if cl[i] != "o"]
for i in hard:
    for j in hard:
        if i != j and len(sub.W(i, j)) == 2 and (cl[i], cl[j]) in (("Pi","al"),("Pi","be"),("al","Pi"),("be","Pi"),("al","be"),("be","al")):
            print("arc", i, cl[i], "->", j, cl[j], sorted(sub.W(i, j)))
