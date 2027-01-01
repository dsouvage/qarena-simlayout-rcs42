"""Exact four-stage windows with canonical representatives."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from route_probe import *

gates_by_wire=[sum(1<<j for j,e in enumerate(edges) if q in e) for q in range(42)]

@lru_cache(None)
def touches(block):
    val=0
    for q in bits(block):
        val |= gates_by_wire[q]
    return val


def all_domains(anch,first,last):
    start=frontiers(first,False)
    end=frontiers(last,True)
    stats=Counter()
    records={}
    @lru_cache(None)
    def forward(left,B):
        return progress(B,False,left)
    @lru_cache(None)
    def backward(right,C):
        return progress(C,True,right)
    @lru_cache(None)
    def compatibleA(left,B):
        a=[x for x in start[left] if not x&B]
        return (len(a),a[0]) if a else (0,None)
    @lru_cache(None)
    def compatibleD(right,C):
        d=[x for x in end[right] if not x&C]
        return (len(d),d[0]) if d else (0,None)
    for left in start:
        for right in end:
            assert not left & right
            allowed=compatibility(ALL ^ left ^ right)
            assert all(allowed[a]==F for a in bits(anch))
            canB=F ^ anch
            canC=F ^ anch
            for _ in range(42):
                old=canB,canC
                canB=sum(1<<b for b in bits(canB)
                         if sum((allowed[c]>>b)&1 for c in bits(canC & ~(1<<b)))>=7)
                canC=sum(1<<c for c in bits(canC)
                         if (allowed[c]&canB&~(1<<c)).bit_count()>=7)
                if old==(canB,canC):
                    break
            for c in picks(canC,7):
                C=c|anch
                nD,D=compatibleD(right,C)
                if not nD:continue
                opt=canB & ~c
                for v in bits(c):
                    opt &= allowed[v]
                if opt.bit_count()<7:continue
                S2=backward(right,C)
                for b in picks(opt,7):
                    B=b|anch
                    nA,A=compatibleA(left,B)
                    if not nA:continue
                    P1=forward(left,B)
                    assert (P1|S2)==ALL
                    stats['families']+=1
                    stats['routes']+=nA*nD
                    # A stage can take every interaction with no ineligible
                    # predecessor and no ineligible successor at that boundary.
                    # P1 and S2 alone suffice for inner eligibility. Outside S2
                    # or P1 a successor/predecessor may block migration.
                    P2=forward(P1,C)
                    S1=backward(S2,B)
                    av=(left, P1&S1&~touches(B), P2&S2&~touches(C), right)
                    assert av[0]|av[1]|av[2]|av[3]==ALL
                    if av not in records:
                        records[av]=[0,(A,B,C,D)]
                    records[av][0]+=nA*nD
    print('anchor',list(bits(anch)),stats,'unique',len(records),flush=True)
    return records
