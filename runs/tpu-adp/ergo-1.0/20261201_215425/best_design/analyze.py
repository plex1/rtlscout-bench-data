lines=[]
for ln,line in enumerate(open('vectors.dat'),1):
    line=line.strip()
    if not line or line.startswith('#'): continue
    p=line.split()
    if len(p)!=6: continue
    wv=int(p[0],16); wd=int(p[1],16); av=int(p[2],16); ad=int(p[3],16); cv=int(p[4],16); cd=int(p[5],16)
    lines.append((ln,wv,wd,av,ad,cv,cd))
print("total cycles",len(lines))
segs=[]
start=0
for i in range(1,len(lines)+1):
    if i==len(lines) or (lines[i][1],lines[i][3])!=(lines[start][1],lines[start][3]):
        segs.append((start,i-1,lines[start][1],lines[start][3]))
        start=i
print("num segments",len(segs))
for s in segs:
    print(f"cycles {s[0]:5d}-{s[1]:5d} len={s[1]-s[0]+1:4d} wv={s[2]} av={s[3]}")
