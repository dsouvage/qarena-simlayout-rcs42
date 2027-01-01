from layer_check import *

class Windows:
    def __init__(self,data,proof):
        self.data=data
        self.full=(1<<len(data))-1
        self.proof=proof
        self.inc=[]
        import numpy as np
        k=(G+7)//8
        for t in range(4):
            raw=b''.join(v[t].to_bytes(k,'little') for v in data)
            rows=np.unpackbits(np.frombuffer(raw,dtype=np.uint8).reshape((-1,k)),axis=1,bitorder='little')
            cells=np.packbits(rows[:,:G].T,axis=1,bitorder='little')
            self.inc.append([int.from_bytes(x,'little')for x in cells])
        self.target=65
    @lru_cache(10000)
    def valid(self,j,t):
        cols=self.inc[t]
        m=self.full
        for g in indices(self.proof.rows[j][0]):
            m&=cols[g]
            if not m:break
        return m
    def reach(self,V,record,target,source=None):
        proof=self.proof
        lb,S=proof.validate(record) if source is None else source
        caps=proof.caps(S,V)
        s,n=proof.bill(caps)
        need(s>0 and target>0,'price normalization')
        score=n*lb/s
        if n*lb<=target*s:return 0,score
        limit=(lb-1)//target
        short=limit*6//7 if proof.discount else limit
        bad=0
        for t,(p,h) in enumerate(zip(S,caps)):
            # Width-two and -three may share a kernel.
            a=min(short//2,max(0,(h[2]+min(limit-h[3],short//2))//2))
            b=min(short,limit-a)
            need(0<=a and 0<=b and 2*a<=short and b<=short and a+b<=limit,'width caps')
            upper=[0,0,a,b,short,limit]
            for j,(g,w) in enumerate(proof.rows):
                if p[j]>upper[w]:bad|=self.valid(j,t)
        return self.full^bad,score

def add_bits(acc,step,mask):
    """Add step on each selected bit lane. Return the overflow lanes."""
    carry=0
    for i,x in enumerate(acc):
        y=mask if step>>i&1 else 0
        acc[i]=x^y^carry
        carry=(x&y)|(x&carry)|(y&carry)
    return carry


def lifted(windows,V,record,target,digits=5,source=None,free=0):
    proof=windows.proof
    if source is None:source=proof.validate(record)
    lb,S=source
    caps=proof.caps(S,V)
    s,n=proof.bill(caps)
    base=(s+n-1)//n
    unit=base+free*(max(0,(lb-1)//target-base))//10
    slack=lb-1-target*unit
    if slack<0:return 0
    short=unit*6//7 if proof.discount else unit
    eligible=windows.full
    extra=defaultdict(list)
    for t,(p,h)in enumerate(zip(S,caps)):
        a=min(short//2,max(0,(h[2]+min(unit-h[3],short//2))//2))
        upper=[0,0,a,min(short,unit-a),short,unit]
        label=V[t]
        for j,(g,w)in enumerate(proof.rows):
            d=p[j]-upper[w]
            if d<=0:continue
            active=windows.valid(j,t)&eligible
            if not active:continue
            if d>slack:
                eligible&=~active
                if not eligible:return 0
                continue
            missed=g&~label
            need(missed,'price scope')
            atom=(missed&-missed).bit_length()-1
            extra[atom].append((d,active))
    acc=[0]*digits
    scale=(1<<digits)-1
    for grp in extra.values():
        live=eligible
        for d,active in sorted(grp,reverse=True,key=lambda x:x[0]):
            x=live&active
            if not x:continue
            q=(d*scale+slack-1)//slack
            eligible&=~add_bits(acc,q,x)
            live&=~x
            if not live:break
        if not eligible:break
    return eligible
