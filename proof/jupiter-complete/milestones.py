"""Disjoint decomposition of the feasible interval union for the middle prefix."""
from pathlib import Path
import sys,time
sys.path.insert(0,str(Path(__file__).resolve().parent))
from boundaries import *


@lru_cache(None)
def count(mask):
    if not mask:return 1
    g=max(indices(mask),key=lambda i:((UP[i]|DN[i])&mask).bit_count())
    return count(mask&~(UP[g]|1<<g))+count(mask&~(DN[g]|1<<g))


def subtract(a,b,c,d):
    if a&~d or c&~b:
        yield a,b
        return
    while c&~a or b&~d:
        y=c&~a
        n=b&~d
        score,g,up=max([(int.bit_count(y&UP[i]),i,True) for i in indices(y)]
                    +[(int.bit_count(n&DN[i]),i,False) for i in indices(n)])
        if up:
            yield a,b&~(DN[g]|1<<g)
            a|=UP[g]|1<<g
        else:
            yield a|UP[g]|1<<g,b
            b&=~(DN[g]|1<<g)


def decomposition(data):
    raw={options(v,1) for v,o in data}
    maximal=[]
    boxes=[]
    for a,b in sorted(raw,key=lambda z:(-count(z[0]^z[1]),z)):
        if any(not c&~a and not b&~d for c,d in maximal):continue
        overlap=[(a,b)]
        for c,d in maximal:
            overlap=[piece for w,x in overlap for piece in subtract(w,x,c,d)]
            if not overlap:break
        boxes.extend(overlap)
        maximal.append((a,b))
    print('intervals',len(raw),'maximal',len(maximal),'boxes',len(boxes))
    for fam in (raw,maximal,boxes):
        print('count',sum(count(a^b) for a,b in fam),'peak',max(count(a^b) for a,b in fam),flush=True)
    return boxes
