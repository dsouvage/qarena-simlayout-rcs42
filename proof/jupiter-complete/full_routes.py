"""Enumerate all necessary full-exchange windows."""
from total_one import pairs
from total_route import *
from kernel_model import AT,UP,DN,G,PRE,indices,union,need
from functools import reduce
from operator import and_
from itertools import combinations
import numpy as np
import math

DROP_FWD=[(1<<j)|DN[j] for j in range(G)]
DROP_REV=[(1<<j)|UP[j] for j in range(G)]


def table(items):
    k=(len(edges)+7)//8
    raw=b''.join(x.to_bytes(k,'little') for x in items)
    data=np.unpackbits(np.frombuffer(raw,dtype=np.uint8).reshape((-1,k)),axis=1,bitorder='little')
    out=np.packbits(data[:,:len(edges)].T,axis=1,bitorder='little')
    return [int.from_bytes(x.tobytes(),'little') for x in out]


def enough(xs):
    n=[0]*6
    for a in xs:
        for i,u in enumerate(n):
            if not a:break
            n[i]=u^a
            a &= u
    return n[5]|n[4]|(n[3]&(n[2]|n[1]|n[0]))


def threshold(m,rev=False,need=9):
    reached=[0]*42
    bad=[None]*42
    ids=range(len(edges))
    for j in reversed(ids) if rev else ids:
        if m>>j&1:continue
        a,b=edges[j]
        reached[a]=reached[b]=r=reached[a]|reached[b]|(1<<a)|(1<<b)
        if 42-r.bit_count()<need:
            if bad[a] is None:bad[a]=j
            if bad[b] is None:bad[b]=j
    return bad

def reflection():
    f=lambda q:7*(5-q//7)+q%7
    rows=defaultdict(list)
    out=[0]*len(edges)
    for j,row in enumerate(edges):rows[tuple(sorted(row))].append(j)
    for j,row in enumerate(edges):
        target=tuple(sorted(f(q) for q in row))
        out[j]=1<<rows[target].pop(0)
    assert not any(rows.values())
    return lambda x:sum(out[j] for j in bits(x))

def block(wires,available,reverse):
    def loss(q):
        u=AT[q]&~available
        if not u:return 0
        return DROP_REV[u.bit_length()-1] if reverse else DROP_FWD[(u&-u).bit_length()-1]
    return ALL^union(loss(i) for i in indices(wires))


def windows2(l,B,C,r):
    P1=block(B,l,False)
    S2=block(C,r,True)
    need(P1|S2==ALL,'forbidden')
    P2=block(C,P1,False)
    S1=block(B,S2,True)
    left=P1&S1&~union(AT[i] for i in indices(B))
    right=P2&S2&~union(AT[i] for i in indices(C))
    return left|(right<<G)


def distinct(L,R):
    columns=set()
    total=0
    for flag,m,opt in pairs(L,R,0):
        # Intersections combine independent disqualifying signals.
        partial=[windows2(L,m,1<<i,R) if flag else windows2(L,1<<i,m,R) for i in indices(opt)]
        values={reduce(and_,row) for row in combinations(partial,9)}
        columns.update(values)
        total+=math.comb(len(partial),9)
    return columns,total

@lru_cache(None)
def selected(n,k):
    # Columns of the incidence table of all k-subsets of n wires.
    if k==0:return (0,)*n
    if n==k:return (1,)*n
    first=comb(n-1,k-1)
    return ((1<<first)-1,)+tuple(a|(b<<first)for a,b in zip(selected(n-1,k-1),selected(n-1,k)))


def placements(l,r):
    B=[0]*42
    C=[0]*42
    total=0
    for flag,fixed,var in pairs(l,r,0):
        n=var.bit_count()
        size=comb(n,9)
        if total+size>32768 and total:
            yield total,B,C
            B=[0]*42
            C=[0]*42
            total=0
        one,other=(B,C)if flag else(C,B)
        full=((1<<size)-1)<<total
        for i in indices(fixed):one[i]|=full
        for i,m in zip(indices(var),selected(n,9)):other[i]|=m<<total
        total+=size
    if total:yield total,B,C


def direct(n,B,C,l,r):
    full=(1<<n)-1
    def stages(blocked,done,reverse):
        blocked=blocked.copy()
        output=[0]*G
        for g in (reversed(range(G))if reverse else range(G)):
            a,b=edges[g]
            lost=(blocked[a]|blocked[b])&~done[g]
            blocked[a]|=lost
            blocked[b]|=lost
            output[g]=full^lost
        return output
    first=stages(B,[full if l>>g&1 else 0 for g in range(G)],False)
    last=stages(C,[full if r>>g&1 else 0 for g in range(G)],True)
    need(all(a|b==full for a,b in zip(first,last)),'middle compatibility')
    second=stages(C,first,False)
    before=stages(B,last,True)
    left=[first[g]&before[g]&~(B[a]|B[b])for g,(a,b)in enumerate(edges)]
    right=[second[g]&last[g]&~(C[a]|C[b])for g,(a,b)in enumerate(edges)]
    # Each lane now carries a pair of interior eligibility masks.
    width=(n+7)//8
    rows=np.frombuffer(b''.join(m.to_bytes(width,'little')for m in left+right),dtype=np.uint8).reshape((-1,width))
    raw=np.unpackbits(rows,axis=1,bitorder='little')[:,:n]
    packed=np.packbits(raw.T,axis=1,bitorder='little')
    return {int.from_bytes(rec,'little')for rec in packed}


def direct_columns(l,r):
    columns=set()
    total=0
    for n,B,C in placements(l,r):
        columns.update(direct(n,B,C,l,r))
        total+=n
    return columns,total

def forward(x,y,rev):
    yy=table(y)
    allmask=(1<<len(y))-1
    for v in x:
        chain=threshold(v,rev,9)
        yield enough([allmask if g is None else yy[g]for g in chain])


def nonlocal_families():
    L=outer(F,0,9)
    R=outer(F,1,9)
    need((len(L),len(R))==(15988,46410),'outer sizes')
    print('outer masks',len(L),len(R),flush=True)
    mirror=reflection()
    p=[mirror(1<<g).bit_length()-1 for g in range(G)]
    need(sorted(p)==list(range(G)) and all(p[p[g]]==g and mirror(PRE[g])==PRE[p[g]] for g in range(G)),
         'reflected interaction order')
    a=[mirror(v)for v in L]
    b=[mirror(v)for v in R]
    need(set(a)==set(L) and set(b)==set(R),'mirrored frontiers')
    import numpy as np
    size=(len(L)+7)//8
    rev=np.empty((len(R),size),dtype=np.uint8)
    for j,z in enumerate(forward(R,L,1)):
        rev[j]=np.frombuffer(z.to_bytes(size,'little'),dtype=np.uint8)
    seen=0
    blk=512
    for i,z in enumerate(forward(L,R,0)):
        if i%blk==0:
            high=min(len(L),i+blk)
            d=np.unpackbits(rev[:,i//8:(high+7)//8],axis=1,bitorder='little')
            part=np.packbits(d.T,axis=1,bitorder='little')
        if L[i]>a[i]:continue
        for j in bits(z&int.from_bytes(part[i%blk],'little')):
            if L[i]==a[i]and R[j]>b[j]:continue
            need(not L[i]&R[j],'prefix suffix overlap')
            seen+=1
            yield L[i],R[j]
    need(seen==30822,'outer pair count')
    print('screened pairs',seen,flush=True)


def aggregate(crosscheck=None):
    start=perf_counter()
    by={}
    total=count=selected=0
    for l,r in nonlocal_families():
        columns,n=distinct(l,r)
        if crosscheck is not None:need((columns,n)==crosscheck(l,r),'direct greedy comparison',l,r)
        if not columns:continue
        total+=n
        count+=len(columns)
        selected+=1
        for z in columns:
            a,b=by.get(z,(0,0))
            by[z]=(l|a,r|b)
    print('outer pairs',selected,'choices',total,'windows',count,'aggregate',len(by),
          'elapsed',round(perf_counter()-start,3),flush=True)
    need((selected,total,count,len(by))==(6656,6652142,2685512,201711),'window count')
    return [(by[z][0],z&ALL,z>>G,by[z][1])for z in sorted(by,key=lambda x:(-x.bit_count()-by[x][0].bit_count()-by[x][1].bit_count(),x))]
