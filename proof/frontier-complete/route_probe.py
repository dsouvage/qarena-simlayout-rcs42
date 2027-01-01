"""Independent reduction of all communication-optimal Frontier block sets."""
from itertools import combinations
from collections import defaultdict,Counter
from functools import lru_cache
from pathlib import Path
import sys,json
from math import comb

HERE = Path(__file__).resolve().parent
BASE = HERE/'simlayout' if (HERE/'simlayout').is_dir() else HERE.parents[1]/'simlayout'
sys.path.insert(0,str(BASE/'syndrome'/'jupiter'))
import proof
obj = proof.instance('F')
edges = [(a,b) for name,(a,*rest),_,_ in obj['gates'] if name=='fsim' for b in rest]
N = 42
F = (1 << N)-1
ALL = (1<<len(edges))-1


def bits(x):
    while x:
        b = x & -x
        yield b.bit_length()-1
        x -= b


def picks(mask,k):
    return (sum(1<<i for i in a) for a in combinations(bits(mask),k))


def progress(blocked,reverse=False,done=0):
    for i in (reversed(range(len(edges))) if reverse else range(len(edges))):
        if done >> i & 1:
            continue
        a,b=edges[i]
        u=(1<<a)|(1<<b)
        if blocked & u:
            blocked |= u
        else:
            done |= 1<<i
    return done


def frontiers(zone,reverse):
    values = defaultdict(list)
    for off in picks(zone,9):
        values[progress(off,reverse)].append(off)
    return values


def compatibility(todo):
    # Sources of an increasing interaction chain ending on each wire.
    reached=[0]*N
    for j in bits(todo):
        a,b = edges[j]
        reached[a]=reached[b]=reached[a]|reached[b]|(1<<a)|(1<<b)
    return [F^x for x in reached]


def restrictions():
    missing=proof.forbidden_chain_complement(obj)
    for p in [(0,1),(35,36)]:
        rows=[row[p[0]]&row[p[1]] for row in missing]
        zone=sum(1<<a for a,z in enumerate(rows) if z.bit_count()>=9)
        final={x for x in rows if x.bit_count()>=9}
        assert len(final)==1,final
        yield sum(1<<v for v in p),zone,final.pop()
