import sys
C = [4017,3784,3406,2896,2276,1567,799]
def w32(x):
    x &= 0xFFFFFFFF
    return x - (1<<32) if x & 0x80000000 else x

def idct1d(b, out_shift):
    # b: list of 8 signed ints (32-bit context)
    c0,c1,c2,c3,c4,c5,c6,c7 = [w32(x) for x in b]
    i0a = w32(c0 + c4)
    i0b = w32(c0 - c4)
    # idx0: mul0=c2*C2, mul1=c6*C6
    t3 = w32(w32(c2*C[1]) + w32(c6*C[5]))
    # idx1
    s7 = w32(w32(c0*C[0]) + w32(c6*C[6]))
    s6 = w32(w32(c4*C[4]) + w32(c2*C[2]))
    t0 = w32(i0a*C[3])
    t0 = w32(t0 + t3); t3n = w32(t0 - t3)
    # careful: original: o_t0 <= o_t0 + o_t3 ; o_t3 <= o_t0 - o_t3 (both use old)
    # idx2 in original code uses o_t0 (old) and o_t3(old)
    old_t0 = w32(i0a*C[3])
    old_t3 = t3
    t0 = w32(old_t0 + old_t3)
    t3 = w32(old_t0 - old_t3)
    t7 = w32(s6 + s7)
    # idx3: m0=c0*C7,m1=c6*C1,m2=c4*C3,m3=c2*C5
    m = [w32(c0*C[6]), w32(c6*C[0]), w32(c4*C[2]), w32(c2*C[4])]
    t4 = w32(w32(m[0]-m[1]) + w32(m[2]-m[3]))
    # idx4: same m
    t0b = w32(m[0]-m[1])
    s5b = w32(m[2]-m[3])
    # idx5: m0=c2*C6, m1=c6*C2, m4=i0b*C4
    m5 = [w32(c2*C[5]), w32(c6*C[1])]
    t3b = w32(m5[0]-m5[1])
    t4b = w32(i0b*C[3])
    t5 = w32(t0b - s5b)
    t6 = w32(s7 - s6)
    # idx6
    t1 = w32(t4b + t3b)
    t2 = w32(t4b - t3b)
    t6_5 = w32(t6 - t5)
    t5_6 = w32(t5 + t6)
    # idx7
    def div256(x):
        ax = abs(x)
        q = ax >> 8
        return -q if x < 0 else q
    s5 = div256(w32(t6_5*181))
    s6 = div256(w32(t5_6*181))
    def shr(x,s):
        # arithmetic shift on 32-bit signed
        return w32(x) >> s
    o = [0]*8
    o[0] = shr(w32(t0+t7), out_shift)
    o[7] = shr(w32(t0-t7), out_shift)
    o[3] = shr(w32(t3+t4), out_shift)
    o[4] = shr(w32(t3-t4), out_shift)
    o[2] = shr(w32(t2+s5), out_shift)
    o[5] = shr(w32(t2-s5), out_shift)
    o[1] = shr(w32(t1+s6), out_shift)
    o[6] = shr(w32(t1-s6), out_shift)
    return o

data = open('vectors.dat').read().split()
nb = len(data)//128
print("blocks", nb)
maxx = 0
minx = 0
maxy = 0
miny = 0
bad = 0
for blk in range(nb):
    co = [int(x,16) for x in data[blk*128:blk*128+64]]
    co = [c - 65536 if c & 0x8000 else c for c in co]
    exp = [int(x,16) for x in data[blk*128+64:blk*128+128]]
    exp = [e - (1<<32) if e & 0x80000000 else e for e in exp]
    # x pass: rows
    xo = [0]*64
    for r in range(8):
        res = idct1d(co[r*8:r*8+8], 11)
        for k in range(8):
            xo[r*8+k] = res[k]
            maxx = max(maxx, res[k]); minx = min(minx, res[k])
    # transpose: y pass on columns; column j of x -> input vector
    yo = [0]*64
    for j in range(8):
        col = [xo[r*8+j] for r in range(8)]
        res = idct1d(col, 15)
        for k in range(8):
            yo[j*8+k] = res[k]  # ? mapping to be verified
    # compare with expected in some ordering: try yo[j*8+k] vs exp
    # determine mapping by matching multiset
    # just print first block diffs
print("x range", minx, maxx, "bits needed", max(maxx.bit_length(), minx.bit_length())+1)
