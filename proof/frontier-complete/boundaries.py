"""Enumerate possible outer-stage interaction assignments on optimal routes."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from kernel_model import *
from moves import from_art


def ideal_sets(mask):
    if not mask:
        yield 0
        return
    g=max(indices(mask),key=lambda i:((UP[i]|DN[i])&mask).bit_count())
    before=(UP[g]|(1<<g))&mask
    for rest in ideal_sets(mask & ~before):
        yield before | rest
    yield from ideal_sets(mask & ~(DN[g]|(1<<g)))


def options(av,t):
    lower=ALL^union(av[t+1:])
    upper=union(av[:t+1])
    return lower,upper


def boundaries(data):
    result=[]
    for t in [0,2]:
        raw={options(av,t) for av,_ in data}
        filtered=[]
        for a,b in sorted(raw,key=lambda ab:-(ab[0]^ab[1]).bit_count()):
            if any((c&a)==c and (d&b)==b for c,d in filtered):continue
            filtered.append((a,b))
        full=set()
        for a,b in filtered:
            for x in ideal_sets(b^a):
                full.add((a|x) ^ (ALL if t else 0))
        result.append(sorted(full))
        print('boundary',t,'intervals',len(raw),'maximal',len(filtered),'unique',len(full),
              'counts',Counter(x.bit_count() for x in full))
    return result
