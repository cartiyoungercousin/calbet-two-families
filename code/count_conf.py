import sys
from model import items
a,b,N=map(int,sys.argv[1:4])
its=items(N,a,b)
Am=[sum(1<<x for x in A) for A,_,_ in its]; Bm=[sum(1<<x for x in B) for _,B,_ in its]; Tm=[sum(1<<x for x in T) for _,_,T in its]
pair=tri=0
for i in range(len(its)):
    ai=Am[i]; ti=Tm[i]
    for j in range(len(its)):
        if i==j: continue
        w=ai&Bm[j]
        if w.bit_count()>=3: continue
        if w & ~ti == 0 or w & ~Tm[j]==0: pair+=1
        else: tri+=1
print(len(its),pair//2,tri)
