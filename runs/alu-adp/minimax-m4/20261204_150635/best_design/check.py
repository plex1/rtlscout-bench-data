import re,subprocess
# quick sanity: simulate the prefix adder logic in python for W=36
def add_prefix(a,b,W=36):
    M=(W-1).bit_length()
    g=[(a>>i)&1 & ((b>>i)&1) for i in range(W)]
    p=[((a>>i)&1)|((b>>i)&1) for i in range(W)]
    t=[((a>>i)&1)^((b>>i)&1) for i in range(W)]
    gt=[g[:]]; pt=[p[:]]
    for l in range(1,M+1):
        G=gt[-1][:]; P=pt[-1][:]
        nG=[0]*W; nP=[0]*W
        for i in range(W):
            LO=(i>>l)<<l
            MID=LO+(1<<(l-1))
            if (i & ((1<<(l-1))-1))==0 and ((i>>(l-1))&1)==0:
                nG[i]=G[i]; nP[i]=P[i]
            elif ((i>>(l-1))&1)==1:
                nG[i]=G[i]|(P[i]&G[MID-1]); nP[i]=P[i]&P[MID-1]
            else:
                nG[i]=G[i]; nP[i]=P[i]
        gt.append(nG); pt.append(nP)
    G=gt[-1]
    s=0
    for i in range(W):
        c = G[i-1] if i>0 else 0
        s |= ((t[i]^c)<<i)
    co=G[W-1]
    return s,co
import random
random.seed(1)
bad=0
for _ in range(20000):
    a=random.getrandbits(36); b=random.getrandbits(36)
    s,co=add_prefix(a,b)
    exp=(a+b)&((1<<36)-1)
    if s!=exp: bad+=1
print("prefix adder mismatches:",bad)
