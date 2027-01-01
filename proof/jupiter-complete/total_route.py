"""Counting reduced candidate domains for RCS total-time attempts."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from route_probe import *
from time import perf_counter

def maximal(choices):
    found=[]
    by=[0]*len(edges)
    for m in sorted(set(choices),key=lambda i:-i.bit_count()):
        candidates=(1<<len(found))-1
        for j in bits(m):
            candidates&=by[j]
            if not candidates:break
        if candidates:continue
        for j in bits(m):by[j]|=1<<len(found)
        found.append(m)
    return found

def outer(zone,reverse,k=9,verbose=False):
    layer=[[ALL]]+[[] for _ in range(k)]
    for j in bits(zone):
        x=progress(1<<j,reverse)
        for t in range(k,0,-1):
            layer[t]=maximal(layer[t]+[x&p for p in layer[t-1]])
        if verbose and j%5==0:print(j,[len(a) for a in layer],flush=True)
    return layer[k]
