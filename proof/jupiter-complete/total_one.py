from total_route import *
from domains import touches

def pairs(l,r,anc):
    allowed=compatibility(ALL&~(l|r))
    if any(~allowed[a]&anc for a in bits(anc)):return
    need=9-anc.bit_count()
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
    a=sum(1<<i for i,row in enumerate(missing) if row[q].bit_count()>=9)
    d=sum(1<<i for i in range(42) if sum(row[q]>>i&1 for row in missing)>=9)
    start=outer(a,0)
    end=outer(d,1)
    return start,end


def run(q):
    t=perf_counter()
    L,R=pre(q)
    @lru_cache(400000)
    def furthest(sofar,blocked,rev):
        return progress(blocked,rev,sofar)
    out=set()
    n=0
    for l in L:
        for r in R:
            assert not l&r
            for rev,m,o in pairs(l,r,1<<q):
                for alt in picks(o,8):
                    B,C=(m,alt|(1<<q)) if rev else (alt|(1<<q),m)
                    S2=furthest(r,C,True)
                    P1=furthest(l,B,False)
                    assert P1|S2==ALL
                    P2=furthest(P1,C,False)
                    S1=furthest(S2,B,True)
                    av=(l,P1&S1&~touches(B),P2&S2&~touches(C),r)
                    assert av[0]|av[1]|av[2]|av[3]==ALL
                    out.add(av)
                    n+=1
    print('anchor',q,len(out),'all',n,'time',perf_counter()-t,flush=True)
    return out
