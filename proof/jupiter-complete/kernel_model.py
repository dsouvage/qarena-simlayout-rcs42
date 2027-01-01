"""Kernel partition model for the exact JUPITER RCS circuit.

All lower-bound checks except optional dual search run in standard Python.
"""
from pathlib import Path
import json,sys,hashlib
from fractions import Fraction
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import chain,combinations

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
DATA=HERE/'simlayout' if (HERE/'simlayout').is_dir() else ROOT/'simlayout'
BUNDLE=DATA/'qarena-simlayout'
SOURCE=(DATA if DATA.parent==HERE else ROOT/'qarena-hardware-lab'/'replays'/'simlayout')/'syndrome'/'jupiter'
sys.path.insert(0,str(BUNDLE/'verifiers'))
import simlayout as official


def need(ok,*reason):
    if not ok:raise AssertionError(reason)


def read(path):
    return json.loads((HERE/Path(path)).read_bytes())


def indices(mask):
    while mask:
        i=mask.bit_length()-1
        yield i
        mask ^= 1<<i


def union(items):
    u=0
    for v in items:u |= v
    return u


def bits(items):
    return union(1<<i for i in items)


def frac(raw):
    return Fraction(int(raw['num'],16),int(raw['den'],16))


OBJ=official.load_instance_strict('sl-rcs42-J')
need(official.instance_problem(OBJ) is None, "instance")
need(OBJ['circuit_sha256']=='3f24ce351b867e5c9c33defe2ce3c669b34ce70ac4d6e8708f678f85e96b6da7',"circuit")
need(OBJ['local_bits']==33 and OBJ['profile']=='J' and OBJ['precision']=='c64',"profile")
M=official.Machine(official.profiles()['J'],42,33,'c64')
K=[M.kernel(d,d) for d in range(8)]
GS=OBJ['gates']
need(all(qs==targets and ((k=='fsim' and len(qs)==2) or len(qs)==1)
         for k,qs,targets,p in GS),"only target gates")
ID=[i for i,(k,*_) in enumerate(GS) if k=='fsim']
G=len(ID)
need(G==355,G)
ALL=(1<<G)-1
F=(1<<42)-1
Q=[bits(GS[i][2]) for i in ID]
AT=[bits(g for g in range(G) if Q[g]>>q&1) for q in range(42)]
PRE=[0]*G
POST=[0]*G
for chainmask in AT:
    seq=sorted(indices(chainmask))
    for i,j in zip(seq,seq[1:]):
        PRE[j]|=1<<i
        POST[i]|=1<<j
UP=[0]*G
DN=[0]*G
for i in range(G):UP[i]=PRE[i]|union(UP[j] for j in indices(PRE[i]))
for i in reversed(range(G)):DN[i]=POST[i]|union(DN[j] for j in indices(POST[i]))
TOUCH=[a|b for a,b in zip(PRE,POST)]


def blocks(cap=7):
    """Every connected order-convex fSim subset up to the width limit.
    A growth step adds a neighboring interaction, then its convex hull.
    The minimum gate id anchors the search to limit the memo table.
    """
    def visit(A,T,U,D,boundary):
        seen.add(A)
        yield A,T.bit_count()
        for i in indices(boundary & ~A & higher):
            u=U | UP[i]
            d=D | DN[i]
            more=((1<<i) | (u & d)) & ~A
            B=A|more
            if B in seen:
                continue
            V=T|Q[i]
            if V.bit_count()>cap:
                continue
            front=boundary
            for j in indices(more):
                V |= Q[j]
                front |= TOUCH[j]
            if V.bit_count()<=cap:
                yield from visit(B,V,u,d,front)
    for root in range(G):
        higher=ALL ^ ((1<<(root+1))-1)
        seen=set()
        yield from visit(1<<root,Q[root],UP[root],DN[root],TOUCH[root])


def source():
    ans=read(SOURCE/'packed4.json')
    report=official.check(OBJ,ans)
    need(report['status']=='accepted',report)
    need(frac(report['score']['comm_time'])==Fraction(3259791969,390625000),"cost")
    return ans,frac(report['score']['kernel_time'])


def deployments(schedule):
    off=set(schedule['node']+schedule['net'])
    rows=[]
    for tag,args in schedule['ops']:
        if tag=='X':
            rows.append(bits(off))
            for i,j in args:
                off.remove(i)
                off.add(j)
    rows.append(bits(off))
    return rows


def windows(off):
    av=[0]*len(off)
    earliest=[]
    for i,x in enumerate(Q):
        low=max((earliest[p] for p in indices(PRE[i])),default=0)
        while low<len(off) and off[low]&x:low+=1
        need(low<len(off),"infeasible",i)
        earliest.append(low)
    latest=[0]*G
    for i in reversed(range(G)):
        high=min((latest[p] for p in indices(POST[i])),default=len(off)-1)
        while high>=0 and off[high]&Q[i]:high-=1
        need(high>=earliest[i],"bad window",i)
        latest[i]=high
        for t in range(earliest[i],high+1):
            if not Q[i]&off[t]:av[t]|=1<<i
    return tuple(av)
