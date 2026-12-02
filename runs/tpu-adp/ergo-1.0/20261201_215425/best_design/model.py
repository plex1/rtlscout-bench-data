N=8; ACCW=32; LAT=15
MASK=(1<<32)-1

def s8(x):
    x&=0xff
    return x-256 if x&0x80 else x

def sx(x,w=32):
    x &= (1<<w)-1
    return x-(1<<w) if x&(1<<(w-1)) else x

class Model:
    # variant 'orig' or 'bcast'; delays = number of registers per row
    def __init__(self, variant='orig', delays=None):
        self.variant=variant
        self.delays=delays or [0]*N
        self.w=[[0]*N for _ in range(N)]
        self.a_h=[[0]*N for _ in range(N)]
        self.psum=[[0]*N for _ in range(N+1)]
        self.sr=[[0]*max(1,i) for i in range(N)]
        self.dr=[[0]*max(1,N-1-j) for j in range(N)]
        self.vpipe=0
        self.bcd=[[0]*max(1,d) for d in self.delays]
        self.a_row=[0]*N
    def step(self,wv,wd,av,ad):
        en = 0 if wv else 1
        ld = wv
        wb=[s8((wd>>(8*j))&0xff) for j in range(N)]
        ab=[s8((ad>>(8*j))&0xff) for j in range(N)]
        old_a_h=[r[:] for r in self.a_h]
        old_psum=[r[:] for r in self.psum]
        old_sr=[r[:] for r in self.sr]
        old_dr=[r[:] for r in self.dr]
        old_w=[r[:] for r in self.w]
        old_bcd=[r[:] for r in self.bcd]
        old_vpipe=self.vpipe
        if ld:
            for i in range(N):
                for j in range(N):
                    self.w[i][j] = wb[j] if i==0 else old_w[i-1][j]
        if en:
            if self.variant=='orig':
                a_left=[0]*N
                for i in range(N):
                    din = ab[i] if av else 0
                    if i==0: a_left[i]=din
                    else:
                        self.sr[i][0]=din
                        for k in range(1,i): self.sr[i][k]=old_sr[i][k-1]
                        a_left[i]=self.sr[i][i-1]
                for i in range(N):
                    for j in range(1,N):
                        self.a_h[i][j]=a_left[i] if j==1 else old_a_h[i][j-1]
                for i in range(N):
                    for j in range(N):
                        a_val = a_left[i] if j==0 else old_a_h[i][j]
                        self.psum[i+1][j] = sx(old_psum[i][j] + a_val*self.w[i][j])
                self.psum[0]=[0]*N
            else:
                for i in range(N):
                    din = ab[i] if av else 0
                    d=self.delays[i]
                    self.bcd[i][0]=din
                    for k in range(1,d): self.bcd[i][k]=old_bcd[i][k-1]
                    self.a_row[i]=self.bcd[i][d-1]
                for i in range(N):
                    for j in range(N):
                        self.psum[i+1][j]=sx(old_psum[i][j]+self.a_row[i]*self.w[i][j])
                self.psum[0]=[0]*N
            for j in range(N):
                D=N-1-j
                if D>0:
                    self.dr[j][0]=self.psum[N][j]
                    for k in range(1,D): self.dr[j][k]=old_dr[j][k-1]
            self.vpipe=((old_vpipe<<1)|(1 if av else 0)) & ((1<<LAT)-1)
        cv=(self.vpipe>>(LAT-1))&1
        cd=0
        for j in range(N):
            D=N-1-j
            if self.variant=='orig':
                val = self.psum[N][j] if D==0 else self.dr[j][D-1]
            else:
                val = self.psum[N][j]
            cd |= (val & MASK) << (32*j)
        return cv,cd

def run(variant,delays=None,verbose=True):
    m=Model(variant,delays)
    errs=0; tot=0
    for ln,line in enumerate(open('vectors.dat'),1):
        line=line.strip()
        if not line or line.startswith('#'): continue
        p=line.split()
        if len(p)!=6: continue
        wv=int(p[0],16); wd=int(p[1],16); av=int(p[2],16); ad=int(p[3],16); ecv=int(p[4],16); ecd=int(p[5],16)
        cv,cd=m.step(wv,wd,av,ad)
        tot+=1
        if cv!=ecv or (ecv and cd!=ecd):
            errs+=1
            if verbose and errs<3:
                print(f"line {ln}")
                for j in range(N-1,-1,-1):
                    e=(ecd>>(32*j))&MASK; g=(cd>>(32*j))&MASK
                    print(f"  col{j} exp={e:08x} got={g:08x} {'OK' if e==g else 'BAD'}")
    print(variant,delays,"errors",errs,"of",tot)
    return errs

if __name__=='__main__':
    run('orig')
    # Derived: original final result = din0[n-15] + sum_{k>=1} din_k[n-14]
    # Broadcast with d_k registers needs: d_0=7, d_k=k+6 (k>=1)
    run('bcast',[7,7,8,9,10,11,12,13])
    run('bcast',[7,8,9,10,11,12,13,14])