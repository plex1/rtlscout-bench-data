import sys
def lzc10(f):
    for i in range(9,-1,-1):
        if (f>>i)&1: return 9-i
    return 9
ok=True
for f in range(1,1024):
    l=lzc10(f)
    # reference: {1'b0,f} << (l+1) in 11 bits
    ref=(f<<(l+1))&0x7FF
    to8 = 1 if (f>>2) else 0
    l8=None
    for i in range(7,-1,-1):
        if ((f>>2)>>i)&1: l8=7-i;break
    if l8 is None: l8=7
    a0=(f<<1)&0x7FF
    a1=((a0<<1)&0x7FF) if (l8&1) else a0
    a2=((a1<<2)&0x7FF) if (l8&2) else a1
    a3=((a2<<4)&0x7FF) if (l8&4) else a2
    a4=(1<<10)|(((f&1))<<9)
    got = a3 if to8 else a4
    if got!=ref:
        print("FAIL f=%d l=%d ref=%o got=%o to8=%d l8=%d"%(f,l,ref,got,to8,l8)); ok=False
print("OK" if ok else "BAD")
