import sys, json
sys.path.insert(0, "c")
from monotest import moves
d = json.load(open(sys.argv[1])); k = int(sys.argv[2]); fam = d["families"][k]["family"]
mv, T, cls = moves(fam)
P = [(frozenset(A), frozenset(B)) for A, B in fam]
S = [A - B for A, B in P]; C = [B - A for A, B in P]
for (i, j, t) in mv:
    if i != j or cls[t] != T[i]:
        Q = cls[t]
        owners = [l for l in range(len(P)) if T[l] == Q]
        print(f"move {i}->{j} label {sorted(Q)} (owners {owners}) | S_i={sorted(S[i])} T_i={sorted(T[i])} C_i={sorted(C[i])} | S_j={sorted(S[j])} T_j={sorted(T[j])} C_j={sorted(C[j])}")
