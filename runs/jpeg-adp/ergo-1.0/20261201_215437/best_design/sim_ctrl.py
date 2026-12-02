# Simulate original transpose rd_addr sequence and map reads
state='IDLE'; rd_idx=0; rd_addr=0; block_rd=0; ready=True
seq=[]
# force a block ready and run
for cyc in range(80):
    # combinational outputs for this cycle
    if state=='ACTIVE':
        seq.append((rd_idx, rd_addr))
    # next-state
    nxt=state
    if state=='IDLE':
        if ready: nxt='SETUP'
    elif state=='SETUP': nxt='ACTIVE'
    elif state=='ACTIVE':
        if rd_idx==63: nxt='IDLE'
    # registers at edge
    if state=='IDLE': rd_addr=0
    elif state=='SETUP': rd_addr=8
    elif state=='ACTIVE':
        k=rd_idx & 7
        if k==0: rd_addr=(rd_addr-8)&15
        elif k==1: rd_addr=(rd_addr+8)&15
        elif k==2: pass
        elif k==3: rd_addr=(rd_addr-8)&15
        elif k==4: rd_addr=(rd_addr+8)&15
        elif k==5: rd_addr=(rd_addr-8)&15
        elif k==6: rd_addr=(rd_addr+1)&15
        elif k==7: rd_addr=(rd_addr+8)&15
    if state=='ACTIVE': rd_idx=(rd_idx+1)&63
    state=nxt
    if len(seq)>=64: break
print(seq)
# Write mapping
writes={}
for idx in range(64):
    bank=idx>>4; addr=idx&15
    writes[(bank,addr)]=idx
print('read vectors (bank0..3):')
for i in range(0,64,8):
    print(i, [writes.get((b,a)) for _,a in seq[i:i+8] for b in range(4)])
