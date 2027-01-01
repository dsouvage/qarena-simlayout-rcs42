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


def maximal(records):
    # For a specified candidate retrieve earlier supersets by intersection
    # of inverted indices, one for each (gate,stage) occurrence.
    sorted_rows=sorted(records,key=lambda row:-sum(x.bit_count() for x in row))
    selected=[]
    bybit=[0]*(4*355)
    union=[0]*4
    for key in sorted_rows:
        packed=sum(x<<(355*i) for i,x in enumerate(key))
        cand=(1<<len(selected))-1
        for pos in bits(packed):
            cand &= bybit[pos]
            if not cand:break
        if cand:continue
        v=1<<len(selected)
        for pos in bits(packed):
            bybit[pos]|=v
        selected.append(key)
        for i,z in enumerate(key):union[i]|=z
    print('maximal',len(selected),'domain sizes',Counter(sum(x.bit_count() for x in k) for k in selected),
          'union',[x.bit_count() for x in union],flush=True)
    return selected
