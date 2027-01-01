"""Necessary nonlocal windows for three exchanges on Frontier."""
from route_probe import *
from domains import maximal as dominant
from kernel_model import AT,UP,DN,G,indices,union,need
from time import perf_counter
import numpy as np
DROP_FWD=[(1<<j)|DN[j] for j in range(G)]
DROP_REV=[(1<<j)|UP[j] for j in range(G)]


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

def table(items):
    k=(len(edges)+7)//8
    raw=b''.join(x.to_bytes(k,'little') for x in items)
    data=np.unpackbits(np.frombuffer(raw,dtype=np.uint8).reshape((-1,k)),axis=1,bitorder='little')
    out=np.packbits(data[:,:len(edges)].T,axis=1,bitorder='little')
    return [int.from_bytes(x.tobytes(),'little') for x in out]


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

def pairs(l,r,anc):
    allowed=compatibility(ALL&~(l|r))
    if any(~allowed[a]&anc for a in bits(anc)):return
    need=10-anc.bit_count()
    b0=c0=F^anc
    for i in bits(anc):b0&=allowed[i]
    c0=sum(1<<c for c in bits(c0) if not anc&~allowed[c])
    while True:
        b=sum(1<<i for i in bits(b0) if sum(allowed[c]>>i&1 for c in bits(c0&~(1<<i)))>=need)
        c=sum(1<<i for i in bits(c0) if (allowed[i]&b&~(1<<i)).bit_count()>=need)
        if b.bit_count()<need or c.bit_count()<need:return
        if (b,c)==(b0,c0):break
        b0,c0=b,c
    if b.bit_count()<c.bit_count():
        # iterate the smaller set first
        for B in picks(b,need):
            opt=sum(1<<i for i in bits(c&~B) if not (B&~allowed[i]))
            if opt.bit_count()<need:continue
            yield 1,B|anc,opt
    else:
        for C in picks(c,need):
            opt=b&~C
            for i in bits(C):opt &= allowed[i]
            if opt.bit_count()<need:continue
            yield 0,C|anc,opt


def pre(q):
    missing=proof.forbidden_chain_complement(obj)
    a=sum(1<<i for i,row in enumerate(missing) if row[q].bit_count()>=10)
    d=sum(1<<i for i in range(42) if sum(row[q]>>i&1 for row in missing)>=10)
    start=outer(a,0,10)
    end=outer(d,1,10)
    return start,end

def enough10(xs):
    n=[0]*6
    for a in xs:
        for i,u in enumerate(n):
            if not a:break
            n[i]=u^a
            a &= u
    return n[5]|n[4]|(n[3]&(n[2]|n[1]))


def screen(x,y,rev):
    yy=table(y)
    allmask=(1<<len(y))-1
    for v in x:
        chain=threshold(v,rev,10)
        yield enough10([allmask if g is None else yy[g] for g in chain])


def full_pairs():
    L=outer(F,0,10)
    R=outer(F,1,10)
    print('frontiers',len(L),len(R),flush=True)
    mirror=reflection()
    left=[mirror(v)for v in L]
    right=[mirror(v)for v in R]
    assert set(left)==set(L)and set(right)==set(R)
    rev=defaultdict(int)
    for j,b in enumerate(screen(R,L,1)):
        for i in bits(b):rev[i]|=1<<j
    count=0
    for i,b in enumerate(screen(L,R,0)):
        l=L[i]
        if l>left[i]:continue
        for j in bits(b&rev[i]):
            r=R[j]
            if l==left[i] and r>right[j]:continue
            count+=1
            yield l,r
    print('sieve',count,flush=True)


def grouped(anchors):
    for q in anchors:
        if q is None:
            yield 0,full_pairs()
        else:
            L,R=pre(q)
            yield 1<<q,((l,r)for l in L for r in R)


def raw(anchors):
    t=perf_counter()
    ret={}
    for anc,it in grouped(anchors):
        counts=Counter()
        for l,r in it:
            assert not l&r
            for flag,m,opt in pairs(l,r,anc):
                for other in picks(opt,10-anc.bit_count()):
                    B,C=(m,other|anc) if flag else (other|anc,m)
                    z=windows2(l,B,C,r)
                    k=(l,z&ALL,z>>len(edges),r)
                    assert k[0]|k[1]|k[2]|k[3]==ALL
                    counts[l,r]+=1
                    ret.setdefault(k,(B,C))
        print('anchor',anc,'prefix pairs',len(counts),'routes',sum(counts.values()),'masks',len(ret),'largest',
              sorted(counts.values(),reverse=True)[:3],'time',perf_counter()-t,flush=True)
    return ret
